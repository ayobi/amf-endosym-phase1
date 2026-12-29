"""Stage 1a (PROTOCOL.md section 7): the host check on Phase 0's runs with known hosts.

For each run of `survey/expected_hosts.tsv`, in order: fetch its reads, write them as FASTA, run SSUplex,
keep its eukaryotic SSU pieces, delete the reads, then place the pieces and apply the rule of section 5 with
`scripts/host_check.py`. At the end every run is scored against what was expected and the report says whether
stage 1a passes.

Phase 0's own code does the fetching, the reading and the SSUplex command, imported from `phase0/scripts`, so
the pieces are cut exactly as Phase 0 cuts them. Two things differ, both on purpose:

- Phase 0 deletes SSUplex's eukaryota output (`run_stage0a_m.py`, SSUPLEX_OTHER), which is the whole reason
  the pieces must be made again rather than read off disk. This script keeps that file and nothing else.
- Phase 0's `mate_fasta` checks each mate's read count against the count its step 1 made. Stage 1a has no
  step 1, so the FASTA is written here, with Phase 0's reader (`assign_reads.records`) and Phase 0's rule for
  a read's name (`run_stage0a_m.first_word`). SSUplex's own summary still has to account for every read.

**Watching it.** Every step prints as it starts and as it ends, because a run can take a long time and
silence says nothing. A run's own summary line comes after its four steps, and the last line of all sums the
time by step.

**Threads.** `--threads` reaches SSUplex and VSEARCH, which both take it, and nothing else: `fastq-dump`
takes no thread count, and writing the FASTA is one Python loop over the reads. So more threads shorten the
SSUplex step alone. Each run prints how long its fetch, FASTA, SSUplex and placement took, and the last line
sums them by step, which says whether more threads would help before anyone changes anything.

**Disk.** A run's reads and FASTA go as soon as its pieces are written, as section 3 says, so one run's reads
are on disk at a time; the largest run here is about 20 million spots. What stays is small: the pieces, the
SSUplex summary and the host-check row. `--keep-reads` keeps them, which is what stage 1b will want for the
three runs it re-runs from scratch.

Usage, from the repository:

  python scripts/run_stage1a.py --work ~/phase1-data --db ~/phase0-data/db --threads 8

`--db` is Phase 0's database folder, the one holding `manifest.json` and `silva/manifest.json`. Everything
resumes: a run whose pieces are written is not fetched again, and a run whose host-check row is written is
not placed again, so the script can be stopped and started. `--only` takes run accessions, to redo a few;
it writes no report, because a few runs cannot say whether the stage passes.
"""
import argparse
import csv
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import time
import types
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
__version__ = "0.1"

PIECES = "eukaryota"           # the one SSUplex output the host check reads
EXPECTED = "expected_hosts.tsv"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


H = load("host_check", HERE / "host_check.py")


def phase0_modules(phase0):
    """Phase 0's fetch, FASTQ reader, name rule, SSUplex command and summary reader, from its own scripts."""
    scripts = (phase0 / "scripts").resolve()
    if not (scripts / "run_t1.py").exists():
        raise SystemExit(f"no Phase 0 scripts in {scripts}: point --phase0 at the Phase 0 checkout")
    sys.path.insert(0, str(scripts))
    import assign_reads as AR          # noqa: E402  the FASTQ reader
    import get_marker_databases as DB  # noqa: E402  parse_ssuplex_summary
    import run_stage0a_m as M          # noqa: E402  first_word, ssuplex_cmd
    import run_t1 as T                 # noqa: E402  fetch, SPOTS
    return types.SimpleNamespace(AR=AR, DB=DB, M=M, T=T)


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def tag_pieces(text, mate, seen):
    """Name each piece for the mate it came from, so both mates' pieces can go in one file. fastq-dump's
    --split-files gives both mates of a spot the same first word, so SSUplex names a piece of mate 1 and a
    piece of mate 2 alike, and the concatenation held the same name twice (found on SRR15311779 in stage
    1a's trial, 2026-12-17; Phase 0 never hit it because it kept the mates apart). A name still repeated
    inside one mate, if SSUplex ever cuts two pieces from one read, gets .2, .3 and so on. Only the names
    change; the pieces and their counts do not. `seen` carries across the mates of one run."""
    out = []
    for line in text.splitlines(True):
        if line.startswith(">"):
            name = line[1:].split(None, 1)[0]
            new, k = f"{name}/{mate}", 2
            while new in seen:
                new, k = f"{name}/{mate}.{k}", k + 1
            seen.add(new)
            out.append(">" + new + "\n")
        else:
            out.append(line)
    return "".join(out)


def repair_pieces(path):
    """Give an already-written pieces file unique names, for a file the old code left with the same name
    twice. The pieces keep their order and their sequences, so nothing has to be fetched again. Returns how
    many names changed."""
    seen, changed, out = set(), 0, []
    for line in Path(path).read_text().splitlines(True):
        if line.startswith(">"):
            name = line[1:].split(None, 1)[0]
            new, k = name, 2
            while new in seen:
                new, k = f"{name}/{k}", k + 1
            changed += new != name
            seen.add(new)
            out.append(">" + new + "\n")
        else:
            out.append(line)
    if changed:
        tmp = Path(str(path) + ".part")
        tmp.write_text("".join(out))
        os.replace(tmp, path)
    return changed


def write_fasta(fq, fa, p0):
    """One mate file as FASTA for SSUplex, with Phase 0's reader and its rule for a read's name. Reads of
    length 0 are left out, as Phase 0 leaves them out. Returns the reads read, zero-length ones included."""
    n = 0
    tmp = Path(str(fa) + ".part")
    with open(tmp, "wb") as out:
        for h, s, _ in p0.AR.records(fq):
            n += 1
            if s:
                out.write(b">" + p0.M.first_word(h) + b"\n" + s + b"\n")
    os.replace(tmp, fa)
    return n


def pieces_of(run, want, args, p0):
    """Write <work>/pieces/<run>.fasta, the run's eukaryotic SSU pieces, and return SSUplex's counts."""
    out = args.work / "pieces" / f"{run}.fasta"
    summary = args.work / "pieces" / f"{run}.ssuplex.json"
    if out.exists() and summary.exists():
        return json.loads(summary.read_text())
    reads = args.work / "reads"
    reads.mkdir(parents=True, exist_ok=True)
    t_fetch = time.time()
    cap = p0.T.SPOTS[want["platform"]]
    if (reads / run / "fetch.json").exists():
        print(f"  {run}: reads already there, no fetch", flush=True)
    else:
        print(f"  {run}: fetching, up to {cap:,} spots", flush=True)
    info, fetched = p0.T.fetch(run, reads, cap, args)
    print(f"  {run}: fetched {info['spots']:,} spots, {len(info['files'])} file(s), "
          f"{sum(info['bytes'].values()) / 1e9:.2f} GB, in {time.time() - t_fetch:.0f}s"
          + ("" if fetched else " (already there)"), flush=True)
    rdir = args.work / "pieces" / f"{run}.work"
    shutil.rmtree(rdir, ignore_errors=True)
    rdir.mkdir(parents=True)
    per_origin, total, parts, seen = {}, 0, [], set()
    spent = {"fetch": time.time() - t_fetch, "fasta": 0.0, "ssuplex": 0.0}
    try:
        for name in info["files"]:
            stem = name.split(".")[0]
            fa = rdir / f"{stem}.fasta"
            t0 = time.time()
            print(f"  {run}: reading {name} as FASTA", flush=True)
            n = write_fasta(reads / run / name, fa, p0)
            spent["fasta"] += time.time() - t0
            print(f"  {run}: SSUplex on {n:,} reads of {name}", flush=True)
            total += n
            cmd = [str(x) for x in p0.M.ssuplex_cmd(fa, rdir / stem, args, args.db_manifest)]
            t0 = time.time()
            with open(rdir / f"{stem}.ssuplex.log", "w") as log:
                log.write("$ " + " ".join(cmd) + "\n")
                log.flush()
                r = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
            spent["ssuplex"] += time.time() - t0
            print(f"  {run}: SSUplex done on {name} in {time.time() - t0:.0f}s", flush=True)
            if r.returncode != 0:
                raise RuntimeError(f"{run}: SSUplex failed on {name} (exit {r.returncode}); "
                                   f"see {rdir / (stem + '.ssuplex.log')}")
            s = p0.DB.parse_ssuplex_summary(rdir / f"{stem}.summary.txt")
            if s["total"] != n:
                raise RuntimeError(f"{run}: SSUplex read {s['total']} of the {n} reads of {name}")
            for k, v in s["per_origin"].items():
                per_origin[k] = per_origin.get(k, 0) + v
            got = rdir / f"{stem}.{PIECES}.fasta"
            if got.exists():
                parts.append(tag_pieces(got.read_text(), stem[len(run):].strip("_") or "1", seen))
        tmp = Path(str(out) + ".part")
        tmp.write_text("".join(parts))
        os.replace(tmp, out)
        H.write_atomic(summary, json.dumps({"run": run, "reads": total, "per_origin": per_origin,
                                            "fetched_now": fetched,
                                            "seconds": {k: round(v, 1) for k, v in spent.items()}},
                                           indent=1) + "\n")
    finally:
        shutil.rmtree(rdir, ignore_errors=True)
    if not args.keep_reads:
        # Only once the pieces and the summary are written. In a finally this throws the fetch away on any
        # failure, which cost a 1.7 GB download when SSUplex was not on PATH (2026-12-17).
        shutil.rmtree(reads / run, ignore_errors=True)
        print(f"  {run}: reads deleted", flush=True)
    return json.loads(summary.read_text())


def already_done(run, args):
    """Whether a run's pieces and its SSUplex counts are both written, so it needs no reads."""
    w = args.work / "pieces"
    return (w / f"{run}.fasta").exists() and (w / f"{run}.ssuplex.json").exists()


def prefetch(run, want, args, p0):
    """Fetch one run's reads, for the pool that runs a run ahead of the loop. It only warms the cache:
    `pieces_of` calls Phase 0's fetch as usual and that returns at once when `fetch.json` is there, so a
    failure here costs nothing but the overlap -- the loop then fetches the run itself, as before."""
    if already_done(run, args):
        return "done"
    try:
        p0.T.fetch(run, args.work / "reads", p0.T.SPOTS[want["platform"]], args)
        return "fetched"
    except Exception as exc:                          # noqa: BLE001 - never fatal, the loop refetches
        print(f"  {run}: fetching ahead failed ({exc.__class__.__name__}: {exc}); the run will fetch it "
              "itself", flush=True)
        return "failed"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", type=Path, required=True, help="where the reads and the pieces go")
    ap.add_argument("--db", type=Path, required=True, help="Phase 0's db/ (manifest.json and silva/)")
    ap.add_argument("--phase0", type=Path, default=ROOT / "phase0", help="the Phase 0 checkout")
    ap.add_argument("--survey", type=Path, default=ROOT / "survey")
    ap.add_argument("--out", type=Path, default=ROOT / "survey", help="where the table and the report go")
    ap.add_argument("--only", nargs="+", default=None, help="only these runs; writes no report")
    ap.add_argument("--keep-reads", action="store_true", help="do not delete each run's reads")
    ap.add_argument("--retry-passes", type=int, default=2,
                    help="after the main pass, retry the runs that failed this many times, waiting "
                         "longer each time (0 to not retry). NCBI goes down for minutes at a time and "
                         "Phase 0's fetch retries only three times in a row, so a blip costs a run")
    ap.add_argument("--retry-wait", type=float, default=30.0,
                    help="minutes to wait before the first retry pass; doubled for each pass after")
    ap.add_argument("--no-fetch-ahead", dest="fetch_ahead", action="store_false",
                    help="fetch each run only when its turn comes, instead of fetching the next run while "
                         "this one is turned into pieces and placed")
    ap.add_argument("--sample", type=int, default=None,
                    help=f"pieces to place in the first pass, {H.SAMPLE} by default; a run whose sample "
                         "leaves it near a threshold is placed in full anyway. 0 places every run in full")
    ap.add_argument("--keep-batches", action="store_true",
                    help="do not delete a run's VSEARCH batch files once its row is written (1.2 GB a "
                         "batch, so 82 GB for a run of 33,691 pieces placed in full)")
    ap.add_argument("--repair-pieces", action="store_true",
                    help="first give every written pieces file unique names (for files the old "
                         "code left with a name twice), then carry on as usual")
    ap.add_argument("--fastq-dump", dest="fastq_dump", default="fastq-dump")
    ap.add_argument("--ssuplex", default="ssuplex")
    ap.add_argument("--vsearch", default="vsearch")
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args(argv)

    p0 = phase0_modules(a.phase0)
    missing_tools = [(f, t) for f, t in (("--fastq-dump", a.fastq_dump), ("--ssuplex", a.ssuplex),
                                         ("--vsearch", a.vsearch)) if shutil.which(t) is None]
    if missing_tools:
        raise SystemExit("not on PATH: " + ", ".join(f"{t} ({f})" for f, t in missing_tools)
                         + "\nPhase 0 pins all three in its conda environment: conda activate phase0-reads")
    a.db_manifest = json.loads((a.db / "manifest.json").read_text())
    silva = json.loads((a.db / "silva" / "manifest.json").read_text())
    a.silva, a.taxonomy = Path(silva["fasta"]), Path(silva["taxonomy"])
    for p in (a.silva, a.taxonomy):
        if not p.exists():
            raise SystemExit(f"{p}, which db/silva/manifest.json names, is not there")

    if a.repair_pieces:
        for f in sorted((a.work / "pieces").glob("*.fasta")) if (a.work / "pieces").exists() else []:
            n = repair_pieces(f)
            print(f"  {f.name}: {n} names made unique" if n else f"  {f.name}: names already unique",
                  flush=True)

    want = read_tsv(a.survey / EXPECTED)
    if a.only:
        chosen = set(a.only)
        want = [w for w in want if w["run"] in chosen]
        missing = chosen - {w["run"] for w in want}
        if missing:
            raise SystemExit(f"not in {EXPECTED}: {', '.join(sorted(missing))}")
    (a.work / "pieces").mkdir(parents=True, exist_ok=True)
    place = types.SimpleNamespace(out=a.work, silva=a.silva, taxonomy=a.taxonomy, vsearch=a.vsearch,
                                  threads=a.threads, sample=a.sample, keep_batches=a.keep_batches)
    (a.work / "host").mkdir(exist_ok=True)

    # The fetch uses the network and no CPU, the rest uses the CPU and no network, so one run's reads come
    # down while the run before it is turned into pieces and placed. One run ahead, so at most two runs'
    # reads are on disk at once. Measured over the survey: about 11 days of fetching beside 16 of compute,
    # which run one after the other without this.
    pool, ahead = None, {}

    def start(k):
        if pool and 0 <= k < len(todo) and todo[k]["run"] not in ahead:
            ahead[todo[k]["run"]] = pool.submit(prefetch, todo[k]["run"], todo[k], a, p0)

    rows, clock, failed, t0 = [], {}, [], time.time()
    todo = list(want)

    # NCBI goes down for minutes at a time, and Phase 0's fetch gives up after three tries in a row, so a
    # blip costs a run. The runs that failed are simply tried again, after a wait that doubles each pass.
    for attempt in range(max(0, a.retry_passes) + 1):
        if attempt:
            wait = a.retry_wait * 2 ** (attempt - 1)
            print(f"\n{len(todo)} runs failed. Waiting {wait:.0f} min, then retry pass {attempt} of "
                  f"{a.retry_passes}.", flush=True)
            time.sleep(wait * 60)
        failed, ahead = [], {}
        pool = ThreadPoolExecutor(max_workers=1) if a.fetch_ahead and not a.repair_pieces else None
        try:
            start(0)
            for i, w in enumerate(todo, 1):
                run, t1 = w["run"], time.time()
                start(i)                                  # i is the next run, `want` being 0-based here
                if run in ahead:
                    ahead.pop(run).result()               # usually finished while the run before was placed
                try:
                    s = pieces_of(run, w, a, p0)
                    t_place = time.time()
                    total = s["per_origin"].get(PIECES, 0)
                    n = a.sample if a.sample is not None else H.SAMPLE
                    of = f"{min(n, total):,} of {total:,}" if n and total > n else f"{total:,}"
                    # A run placed in an earlier pass already has its row, so say so rather than
                    # printing "placing" and then spending no time on it, which read as work being done.
                    replay = (a.work / "host" / f"{run}.json").exists()
                    if not replay:
                        print(f"  {run}: placing {of} eukaryotic pieces against SILVA", flush=True)
                    row = H.check_run(run, a.work / "pieces" / f"{run}.fasta", place)
                except Exception as exc:                  # noqa: BLE001
                    # One run that will not fetch, or will not place, must not end the other 132. It is
                    # recorded as an error and the loop goes on; no row is written for it, so the next pass
                    # tries it again. Without this a single bad accession killed a job 40 runs in
                    # (SRR9002096, 2026-12-22).
                    failed.append((run, f"{exc.__class__.__name__}: {exc}"))
                    print(f"[{i}/{len(todo)}] {run}: ERROR, going on -- "
                          f"{exc.__class__.__name__}: {exc}", flush=True)
                    continue
                t = dict(s.get("seconds") or {}, place=round(time.time() - t_place, 1))
                if replay:
                    print(f"[{i}/{len(todo)}] {run}: {row['verdict']} (row from an earlier pass)",
                          flush=True)
                    rows.append(row)
                    continue
                print(f"[{i}/{len(todo)}] {run}: {row['verdict']} (a {row['amf']}, f {row['fungal']}, e "
                      f"{row['placed']}; {total:,} eukaryotic pieces of {s['reads']:,} reads) "
                      f"{time.time() - t1:.0f}s total: "
                      + ", ".join(f"{k} {v:.0f}s" for k, v in t.items() if v), flush=True)
                rows.append(row)
                for k, v in t.items():
                    clock[k] = clock.get(k, 0.0) + v
        finally:
            if pool:
                for f in ahead.values():                  # a run fetched ahead that the loop never reached
                    f.cancel()
                pool.shutdown(wait=False, cancel_futures=True)

        if not failed:
            break
        bad = {r for r, _ in failed}
        todo = [w for w in want if w["run"] in bad]
    rows.sort(key=lambda r: r["run"])
    if failed:
        print(f"\n{len(failed)} runs failed and were skipped:")
        for run, why in failed:
            print(f"  {run}: {why}")
        print("  No row was written for any of them, so the next pass tries them again.")
    if a.only:
        print(f"\n{len(rows)} runs in {(time.time() - t0) / 60:.0f} min. No report: --only cannot say "
              f"whether stage 1a passes. Their rows are in {a.work / 'host'}.")
        return rows
    if failed:
        raise SystemExit(f"stage 1a: {len(rows)} runs done, {len(failed)} failed. No report until every "
                         f"run has a row; fix or exclude the failures and run again.")
    with open(a.out / "host_check.tsv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, H.COLS, delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)
    names, genera = H.silva_names(a.taxonomy)
    H.write_atomic(a.out / "HOST_CHECK.md",
                   H.report(rows, want, names, genera,
                            [str(a.silva), str(a.taxonomy), str(a.survey / EXPECTED)]))
    verdicts = {v: sum(1 for r in rows if r["verdict"] == v) for v in ("pass", "fail", "unchecked")}
    print(f"\n{len(rows)} runs in {(time.time() - t0) / 60:.0f} min: {verdicts}\n"
          f"time by step, over the runs done now: "
          + ", ".join(f"{k} {v / 60:.0f} min" for k, v in sorted(clock.items(), key=lambda x: -x[1]) if v)
          + f"\n"
          f"-> {a.out / 'host_check.tsv'} and {a.out / 'HOST_CHECK.md'} (its last line says whether "
          f"stage 1a passes)")
    return rows


if __name__ == "__main__":
    main()
