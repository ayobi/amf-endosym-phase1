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
    per_origin, total, parts = {}, 0, []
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
                parts.append(got.read_text())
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


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", type=Path, required=True, help="where the reads and the pieces go")
    ap.add_argument("--db", type=Path, required=True, help="Phase 0's db/ (manifest.json and silva/)")
    ap.add_argument("--phase0", type=Path, default=ROOT / "phase0", help="the Phase 0 checkout")
    ap.add_argument("--survey", type=Path, default=ROOT / "survey")
    ap.add_argument("--out", type=Path, default=ROOT / "survey", help="where the table and the report go")
    ap.add_argument("--only", nargs="+", default=None, help="only these runs; writes no report")
    ap.add_argument("--keep-reads", action="store_true", help="do not delete each run's reads")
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

    want = read_tsv(a.survey / EXPECTED)
    if a.only:
        chosen = set(a.only)
        want = [w for w in want if w["run"] in chosen]
        missing = chosen - {w["run"] for w in want}
        if missing:
            raise SystemExit(f"not in {EXPECTED}: {', '.join(sorted(missing))}")
    (a.work / "pieces").mkdir(parents=True, exist_ok=True)
    place = types.SimpleNamespace(out=a.work, silva=a.silva, taxonomy=a.taxonomy, vsearch=a.vsearch,
                                  threads=a.threads)
    (a.work / "host").mkdir(exist_ok=True)

    rows, clock, t0 = [], {}, time.time()
    for i, w in enumerate(want, 1):
        run, t1 = w["run"], time.time()
        s = pieces_of(run, w, a, p0)
        t_place = time.time()
        print(f"  {run}: placing {s['per_origin'].get(PIECES, 0):,} eukaryotic pieces against SILVA",
              flush=True)
        row = H.check_run(run, a.work / "pieces" / f"{run}.fasta", place)
        t = dict(s.get("seconds") or {}, place=round(time.time() - t_place, 1))
        print(f"[{i}/{len(want)}] {run}: {row['verdict']} (a {row['amf']}, f {row['fungal']}, e "
              f"{row['placed']}; {s['per_origin'].get(PIECES, 0):,} eukaryotic pieces of {s['reads']:,} "
              f"reads) {time.time() - t1:.0f}s total: "
              + ", ".join(f"{k} {v:.0f}s" for k, v in t.items() if v), flush=True)
        rows.append(row)
        for k, v in t.items():
            clock[k] = clock.get(k, 0.0) + v

    rows.sort(key=lambda r: r["run"])
    if a.only:
        print(f"\n{len(rows)} runs in {(time.time() - t0) / 60:.0f} min. No report: --only cannot say "
              f"whether stage 1a passes. Their rows are in {a.work / 'host'}.")
        return rows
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
