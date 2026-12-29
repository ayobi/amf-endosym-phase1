#!/usr/bin/env python3
"""The survey's per-run pipeline (PROTOCOL.md 4.1), run through Phase 0's own functions.

The survey applies Phase 0's method to 704 runs, so it does not reimplement that method: it calls
`run_t1`'s functions, in `run_t1`'s order, on a runs table of `run_t1`'s shape (2.6). What is the
survey's own is only what 4.1 says is: where each reused run's inputs come from (2.5,
`survey/reuse_sources.tsv`), that the read-file check is conditional (`scripts/survey_assign.py`), and
that the calls come from the survey's caller rather than T1's (4.3, `scripts/survey_caller.py`).

What is deliberately left out of T1's step: its controls (`controls.tsv`, `k1`), its B+/B-/plant arms,
and its own `calls`. T1's `build` is still used, for the levels, because 4.1 step 5 asks for cross-talk
within a BioProject over the survey's runs and `build` judges it over exactly the runs it is given.

  python3 scripts/run_survey.py --work ~/phase1-data --phase0 ~/phase0-data [--runs SRR... ] [--dry-run]

The stage 1b check (`scripts/run_stage1b.py`) runs this on three Phase 0 runs and compares the levels
with Phase 0's own. Those three are reused, so that check fetches nothing.
"""
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "phase0" / "scripts"))
sys.path.insert(0, str(ROOT / "scripts"))

import assign_reads as AR            # noqa: E402  step 1's reader and rule
import call_lineages as C            # noqa: E402  labels, levels and calls
import get_marker_databases as DB    # noqa: E402  tool versions
import get_silva as GS               # noqa: E402  VSEARCH version
import rescore_stage0a_m as R        # noqa: E402  entry 8's VSEARCH command, SSU pieces
import run_stage0a_m as M2           # noqa: E402  step 2's route functions
import run_t1 as T                   # noqa: E402  Phase 0's step, whose functions this calls
import survey_assign as SA           # noqa: E402  assigned() with the conditional read-file check
import survey_caller as SC           # noqa: E402  4.3's caller

__version__ = "0.1"

# t and m exactly as stage 0a settled them, in Phase 0's committed `stage0a/fractions_entry10.tsv` and
# `stage0a/marker_share_entry10.tsv`. They are read from those files every run and checked against these,
# so a survey run can never quietly use a different pair. Written out in full, not rounded: the check is
# exact, and a rounded constant would reject the right numbers.
T_PINNED, M_PINNED = 0.0009395525, 0.001403233296
SUBDIRS = ("reads", "assign", "route", "split", "organelle", "sylph", "place")
OUT_LEVELS, OUT_CALLS, OUT_MD = "levels.tsv", "calls.tsv", "SURVEY.md"
# Phase 0's own columns, plus the three the survey adds so that a call changed by dropping E5's lab part
# (4.3) is on the record next to Phase 0's own answer rather than only in a summary line.
SURVEY_CALL_COLS = None          # filled from run_t1's at import, below


SURVEY_CALL_COLS = list(T.CALL_COLS) + ["e5_changed", "phase0_call", "phase0_basis"]


def write_outputs(out_dir, runs, levels, calls, meta, log=print):
    """`survey/levels.tsv`, `survey/calls.tsv` and `survey/SURVEY.md`.

    The columns and the formatting are Phase 0's (`run_t1.LEVEL_COLS`, `CALL_COLS`, `fmt`, `yn`), so a
    survey levels table can be compared with Phase 0's row for row -- which is what stage 1b does. Three
    columns are added to the calls, for 4.3's comparison with Phase 0's caller. Everything is written to
    a .part first and moved into place, so a half-written table is never left behind.
    """
    def level_row(x):
        v = {**x, "fungal_reads": x["fungal"], "informative": T.yn(x["informative"]),
             "cross_talk": T.yn(x["cross_talk"]), "N": T.fmt(x["N"]), "fraction": T.fmt(x["fraction"]),
             "sylph_ani": T.fmt(x["sylph_ani"], ".2f"), "spread": T.fmt(x["spread"], ".2f"),
             "spread_cap": T.yn(x["spread_cap"])}
        return "\t".join(str(v[c]) for c in T.LEVEL_COLS) + "\n"

    def call_row(c):
        return "\t".join(("yes" if c[k] else "no") if k in ("signal", "e1", "e2", "e5") else str(c[k])
                          for k in SURVEY_CALL_COLS) + "\n"

    out = {OUT_LEVELS: "\t".join(T.LEVEL_COLS) + "\n" + "".join(level_row(x) for x in levels),
           OUT_CALLS: "\t".join(SURVEY_CALL_COLS) + "\n" + "".join(call_row(c) for c in calls)}

    units = {r["unit"] for r in runs}
    by_call = Counter(c["call"] for c in calls)
    by_cat = Counter(c["category"] for c in calls)
    changed = [c for c in calls if c["e5_changed"] == "yes"]
    resident = [c for c in calls if c["call"] == "resident"]
    md = ["# The survey", "",
          f"Made by run_survey.py v{__version__} (call_lineages.py v{C.__version__}, "
          f"survey_caller.py v{SC.__version__}) on {meta['made']}, with minimap2 {meta['minimap2']} and the "
          f"full index (refs.fna md5 {meta['refs_md5']}).",
          f"Rule: PROTOCOL.md 4.1, with the caller of 4.3. t = {meta['t']:.4g} and m = {meta['m']:.4g}, read "
          "from Phase 0's `stage0a/fractions_entry10.tsv` and `stage0a/marker_share_entry10.tsv`.",
          f"{len(runs)} runs in {len(units)} units, {meta['reused']} of them reusing Phase 0's per-run "
          f"outputs (2.5); {len(levels)} level rows and {len(calls)} calls.", "",
          "## Calls", "", "| Call | Units and lineages |", "| --- | --- |"]
    md += [f"| {k} | {v} |" for k, v in sorted(by_call.items(), key=lambda kv: -kv[1])]
    md += ["", "## Categories", "", "| Category | Calls |", "| --- | --- |"]
    md += [f"| {k} | {v} |" for k, v in sorted(by_cat.items(), key=lambda kv: -kv[1])]
    md += ["", "## Called resident", ""]
    md += [f"- {c['unit']} - {c['lineage']} ({c['category']}): {c['basis']}" for c in resident] or ["None."]
    md += ["", "## Where E5's lab part mattered (4.3)", ""]
    md += [f"- {c['unit']} - {c['lineage']}: the survey calls it {c['call']} ({c['basis']}); Phase 0's caller "
           f"would call it {c['phase0_call']} ({c['phase0_basis']})" for c in changed] or \
          ["No call differs from Phase 0's caller."]
    out[OUT_MD] = "\n".join(md) + "\n"

    out_dir.mkdir(parents=True, exist_ok=True)
    for name, text in out.items():
        part = out_dir / (name + ".part")
        part.write_text(text)
        part.replace(out_dir / name)
        log(f"-> {out_dir / name}")
    return out


def read_sources(path):
    """{run: row} from survey/reuse_sources.tsv (2.5)."""
    with open(path, newline="") as fh:
        return {r["run"]: r for r in csv.DictReader(fh, delimiter="\t")}


def setup(args):
    """Phase 0's own checks and `ctx`, as `run_t1.main` builds them.

    This mirrors run_t1.py's setup rather than calling it, because that code is inside its `main` and
    Phase 0 is locked. `tests/check_run_survey.py` reads run_t1.py and checks that the keys built here
    are still exactly the keys it builds, so the two cannot drift apart unnoticed.
    """
    info, lineage_of, _, hosts = AR.load_index(args.index)
    if info.get("set") != "full":
        raise RuntimeError(f"{args.index} is the {info.get('set')} index; the survey uses the full references")
    if not (args.index / "organelles.fna").exists():
        raise RuntimeError(f"{args.index} has no organelles.fna: it was built before entry 10")
    overlaps = Path(args.refdir) / "overlaps.tsv"
    mm2 = subprocess.run([args.minimap2, "--version"], capture_output=True, text=True, check=True).stdout.strip()
    if mm2 != info["minimap2"]:
        raise RuntimeError(f"minimap2 here is {mm2}, but the index was built with {info['minimap2']}")
    sylph_v = DB.tool_output([args.sylph, "--version"]).strip().splitlines()[0]
    if sylph_v != info["sylph"]:
        raise RuntimeError(f"sylph here is '{sylph_v}', but the index was built with '{info['sylph']}'")
    silva = json.loads((args.phase0 / "db" / "silva" / "manifest.json").read_text())
    vsearch = GS.vsearch_version(args.vsearch)
    if vsearch != silva["vsearch"]:
        raise RuntimeError(f"VSEARCH {vsearch} is not the {silva['vsearch']} get_silva.py checked")
    args.silva_fasta = silva["fasta"]
    db = json.loads((args.phase0 / "db" / "manifest.json").read_text())
    lin_rows = M2.read_tsv(Path(args.refdir) / "lineages.tsv")

    bact_kinds = {x["lineage"]: x["kind"] for x in lin_rows if x["kind"] in ("endosymbiont", "contaminant")}
    order = [x for x in ("CaGg", "CaMg/MRE", "Mycoavidus") if x in bact_kinds] + \
        sorted(x for x in bact_kinds if x not in ("CaGg", "CaMg/MRE", "Mycoavidus"))
    ctx = {"mmi": args.index / AR.INDEX_FILE["short"], "lineage_of": lineage_of, "hosts": hosts,
           "mask": AR.load_mask(overlaps), "minimap2": mm2, "refs_md5": info["refs_md5"],
           "overlaps_md5": AR.md5_of(overlaps), "bacterial": set(bact_kinds), "bacterial_order": order,
           "syldb": args.index / "bacteria.syldb", "acc_lineage": {x["accession"]: x["lineage"] for x in lin_rows},
           "organelles": args.index / "organelles.fna"}
    return ctx, db, silva


def stage_values(args):
    """t and m, read from Phase 0's repository and checked against the pinned pair.

    They come from Phase 0's committed outputs, not from its work directory: `stage0a/fractions_entry10.tsv`
    is a file of the repository, which is why `run_t1` takes `--stage0a-dir` as a path relative to the
    repository root.
    """
    t, m = T.stage_values(args.phase0_repo / "stage0a")
    if (t, m) != (T_PINNED, M_PINNED):
        raise RuntimeError(f"stage 0a gives t={t!r}, m={m!r}, not the pinned t={T_PINNED!r}, m={M_PINNED!r}")
    return t, m


def sylph_source(src, phase0, work, run):
    """Link a reused run's sylph profile into the survey's own tree. False when it has none (2.5)."""
    out = work / "sylph" / f"{run}.tsv"
    if out.exists():
        return True
    if not src or not src.get("sylph_dir"):
        return False
    p = phase0 / src["sylph_dir"] / "sylph" / f"{run}.tsv"
    if not p.is_file():
        return False
    out.parent.mkdir(parents=True, exist_ok=True)
    out.symlink_to(p.resolve())
    return True


def per_run(runs, sources, args, ctx, db, log=print):
    """Everything that needs a run's reads, one run at a time, and then the reads go.

    The survey fetches 561 runs, about 0.89 Tbytes of them (2.4), which is more than the disk holds, so
    they cannot all be fetched and then processed: each run is fetched, assigned, routed and profiled,
    its SSU pieces are kept, and its reads are deleted before the next run is fetched. This is the shape
    stage 1a used, for the same reason. The next run is fetched while the current one is processed,
    since fetching is the slow part.

    What survives a run is small: its route directory, its SSU pieces, its sylph profile and its counts.
    Placing the pieces is a pooled step over every run (4.1 step 3), so it waits until this is done, and
    the organelle and split checks after it read the route directory rather than the reads.

    A reused run (2.5) is never fetched and its reads are never looked for, so nothing here deletes
    anything of Phase 0's.
    """
    work, phase0 = args.work, args.phase0
    files, counts, adirs, rdirs = {}, {}, {}, {}
    found, pieces, sm_tax, sylph = {}, {}, {}, {}
    failed = []
    todo = [r for r in runs]
    new = [r["run"] for r in runs if r["run"] not in sources]
    log(f"{len(todo)} runs: {len(new)} to fetch, {len(todo) - len(new)} reusing Phase 0's outputs")

    pool = ThreadPoolExecutor(max_workers=1)
    pending = {}

    def start(k):
        """Fetch runs[k] in the background, if it is one that needs fetching."""
        if k >= len(todo) or args.dry_run:
            return
        r = todo[k]
        if r["run"] in sources or r["run"] in pending:
            return
        if (work / "reads" / r["run"] / "fetch.json").exists():
            return
        pending[r["run"]] = pool.submit(T.fetch, r["run"], work / "reads", T.SPOTS[r["platform"]], args)

    try:
        start(0)
        for k, r in enumerate(todo):
            run = r["run"]
            src = sources.get(run)
            start(k + 1)
            try:
                if src:
                    adirs[run] = phase0 / src["assign_dir"] / "assign" / run
                    rsrc = phase0 / src["route_dir"] / "route" / run if src["route_dir"] else None
                    files[run], counts[run] = SA.assigned(adirs[run], r["platform"], ctx, rsrc,
                                                          dna=r["route"] == "ssu+singlem",
                                                          route_none=r["route"] == "none")
                else:
                    if run in pending:
                        pending.pop(run).result()
                    fj = work / "reads" / run / "fetch.json"
                    if not fj.exists():
                        if args.dry_run:
                            continue
                        raise RuntimeError("no reads were fetched")
                    fi = json.loads(fj.read_text())
                    adirs[run] = work / "assign" / run
                    rsrc = work / "route" / run
                    if not args.dry_run:
                        T.assign(run, [work / "reads" / run / f for f in fi["files"]], adirs[run],
                                 r["platform"], args)
                    files[run], counts[run] = SA.assigned(adirs[run], r["platform"], ctx)

                if r["route"] != "none":
                    if src and not (rsrc / "route.json").exists():
                        raise RuntimeError(f"{rsrc} has no finished route, though reuse_sources.tsv names it")
                    rdirs[run] = work / "route" / run
                    if not (rdirs[run] / "route.json").exists() and not args.dry_run:
                        log(f"{run}: route" + (" (the tools' outputs used again)" if src else ""))
                    if not args.dry_run:
                        T.route_view(r, files[run], rsrc, rdirs[run], args, db, ctx)
                        found[run] = T.routed_found(r, rdirs[run])
                        pieces[run] = R.ssu_sequences(rdirs[run], {k_ for k_, v in found[run].items() if v[1]})
                        sm_tax[run] = T.singlem_taxonomies(rdirs[run],
                                                           {k_ for k_, v in found[run].items() if v[2]})

                # sylph needs the reads when there is no cached profile, so it happens before they go.
                if not args.dry_run:
                    out = work / "sylph" / f"{run}.tsv"
                    # A reused run with no cached profile has file paths but no files: 2.5's 13 runs keep
                    # an empty profile, so the reads must be there, not merely named.
                    have_reads = bool(files.get(run)) and all(fq.is_file() for fq, _ in files[run])
                    if sylph_source(src, phase0, work, run) or have_reads:
                        sylph[run] = T.sylph(files.get(run, []), out, args, ctx)
                    else:
                        log(f"{run}: no sylph profile and no reads; sylph_ani stays empty")
                        sylph[run] = {}

                if not src and not args.keep_reads and not args.dry_run:
                    shutil.rmtree(work / "reads" / run, ignore_errors=True)
                    log(f"{run}: reads deleted")
            except (OSError, KeyError, ValueError, RuntimeError, json.JSONDecodeError) as e:
                failed.append(f"{run}: {e}")
                log(f"FAILED: {run}: {e}")
                rdirs.pop(run, None)
    finally:
        for f in pending.values():
            f.cancel()
        pool.shutdown(wait=False)
    return files, counts, adirs, rdirs, found, pieces, sm_tax, sylph, failed


def make_data(runs, counts, adirs, rdirs, found, pieces, sm_tax, hits, tax, sylph, args, ctx, log=print):
    """The per-run dict `build` takes, exactly as T1 fills it (run_t1.py, the block after `place`)."""
    work = args.work
    data = {}
    for r in runs:
        run = r["run"]
        if run not in counts:
            continue
        c = counts[run]
        d = data[run] = {"reads": c[("total", "reads in input")], "fungal": c[("fungal", "fungal reads for E2")],
                         "mapped": {lin: c.get(("lineage", lin), 0) for lin in ctx["bacterial"]},
                         "spread": AR.read_spread(adirs[run] / "spread.tsv") if r["kind"] == "DNA" else None,
                         "route": None, "split": Counter(), "placements": defaultdict(Counter), "stats": Counter()}
        if run in rdirs:
            organelle = T.organelle_check(found[run], rdirs[run], work / "organelle" / f"{run}.json", args, ctx)
            split = T.split_check(found[run], rdirs[run], work / "split" / f"{run}.json", args, ctx)
            d["route"], st = Counter(), d["stats"]
            for key, (pos, a, b) in found[run].items():
                st["found"] += 1
                piece = pieces[run][key] if a else None
                ssu = C.ssu_label(hits.get(R.seq_id(piece), []), tax, len(piece)) if a else None
                sml = C.singlem_label(sm_tax[run][key]) if b else None
                if ssu:
                    if ssu[0] == C.UNPLACED:
                        st["ssu_several" if ssu[2] == C.SEVERAL_GENERA else "ssu_short"] += 1
                    else:
                        st["ssu_kept" if ssu[0] == "kept" else "ssu_" + ssu[0].split()[0]] += 1
                if sml and sml[0] == "kept":
                    st["sm_kept"] += 1
                label = C.read_label(ssu, sml)
                if label is None:
                    continue
                if (key[0], pos) in organelle:                  # entry 10
                    st["organelle_dna"] += 1
                    continue
                if (key[0], pos) in split:
                    lin = split[(key[0], pos)]
                    st["split_bact" if lin else "split_host"] += 1
                    if lin:
                        d["split"][lin] += 1
                    continue
                d["route"][label] += 1
                if label[0] == "novel":
                    lname = C.NOVEL_SSU if label[1] == "SSU" else C.NOVEL_SINGLEM
                    d["placements"][lname][(ssu if ssu and ssu[0] == "kept" else sml)[2]] += 1
        # sylph ran in the per-run pass, while the reads were still there.
        d["sylph"] = sylph.get(run, {})
    return data


def survey_calls(levels, runs, joiner, data):
    """4.3's calls: `build`'s own loop over lineages and units, with the survey's caller in place of
    Phase 0's. Returns a row per unit and lineage, with Phase 0's call beside the survey's so that a
    difference from dropping E5's lab part is on the record rather than silent."""
    units = []
    for r in runs:
        if r["unit"] not in [u for u, _ in units]:
            units.append((r["unit"], r))
    lineages, seen = [], set()
    for x in levels:
        key = (x["lineage"], x["source"])
        if key not in seen:
            seen.add(key)
            lineages.append(key)
    out = []
    for lin, source in lineages:
        recs = [x for x in levels if x["lineage"] == lin]
        members = ", ".join(joiner.members[lin]) if lin in getattr(joiner, "members", {}) else ""
        category = SC.category_of(lin, source, members)
        for unit, first in units:
            mine = [x for x in recs if x["unit"] == unit]
            if not mine:
                continue
            survey, phase0 = SC.call_unit(mine, recs, category, first["isolate"])
            places = ""
            if category == "novel":
                pc = Counter()
                for x in mine:
                    pc.update(data[x["run"]]["placements"].get(lin, {}))
                places = "; ".join(f"{p} ({n})" for p, n in pc.most_common(5))
            out.append({"unit": unit, "scored": first["scored"], "lineage": lin, "source": source,
                        "members": members, "placements": places, "category": category,
                        "e5_changed": "yes" if SC.e5_changed(survey, phase0) else "no",
                        "phase0_call": phase0["call"], "phase0_basis": phase0["basis"], **survey})
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", type=Path, required=True, help="the survey's own work directory")
    ap.add_argument("--phase0", type=Path, required=True, help="Phase 0's work directory")
    ap.add_argument("--index", type=Path, default=None, help="[PHASE0/index/full]")
    ap.add_argument("--phase0-repo", type=Path, default=ROOT / "phase0",
                    help="Phase 0's repository, which holds its committed outputs [REPO/phase0]")
    ap.add_argument("--refdir", default=None, help="[PHASE0_REPO/references]")
    ap.add_argument("--survey", type=Path, default=ROOT / "survey")
    ap.add_argument("--out", type=Path, default=ROOT / "survey", help="where the tables go [REPO/survey]")
    ap.add_argument("--runs", nargs="*", default=None, help="only these runs")
    ap.add_argument("--dry-run", action="store_true", help="resolve and check, run no tool")
    ap.add_argument("--keep-reads", action="store_true",
                    help="do not delete a fetched run's reads once it is routed (needs the full 0.89 Tbytes)")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--fastq-dump", default="fastq-dump")
    ap.add_argument("--minimap2", default="minimap2")
    ap.add_argument("--ssuplex", default="ssuplex")
    ap.add_argument("--conda", default=os.environ.get("CONDA_EXE") or shutil.which("conda"))
    ap.add_argument("--singlem-env", default="phase0-markers")
    ap.add_argument("--vsearch", default="vsearch")
    ap.add_argument("--sylph", default="sylph")
    a = ap.parse_args(argv)
    a.work, a.phase0 = a.work.expanduser(), a.phase0.expanduser()
    a.phase0_repo = a.phase0_repo.expanduser()
    a.refdir = a.refdir or str(a.phase0_repo / "references")
    a.index = (a.index or a.phase0 / "index" / "full").expanduser()
    for sub in SUBDIRS:
        (a.work / sub).mkdir(parents=True, exist_ok=True)

    runs = T.read_runs(a.survey / "phase0_runs.tsv")
    sources = read_sources(a.survey / "reuse_sources.tsv")
    if a.runs:
        runs = [r for r in runs if r["run"] in set(a.runs)]
        if not runs:
            raise SystemExit(f"none of {a.runs} is in phase0_runs.tsv")
    print(f"{len(runs)} runs, {sum(1 for r in runs if r['run'] in sources)} of them reused")

    ctx, db, silva = setup(a)
    t, m = stage_values(a)
    print(f"t={t}, m={m}; index {ctx['refs_md5'][:8]}")

    files, counts, adirs, rdirs, found, pieces, sm_tax, sylph, failed = per_run(runs, sources, a, ctx, db)
    if failed:
        print(f"\n{len(failed)} run(s) not ready, so nothing was written:\n" + "\n".join(failed), file=sys.stderr)
        return 1
    if a.dry_run:
        reused = [r for r in runs if r["run"] in sources]
        unfetched = [r for r in runs if r["run"] not in sources and
                     not (a.work / "reads" / r["run"] / "fetch.json").exists()]
        print(f"dry run: {len(counts)} of the {len(reused)} reused runs resolved, {len(rdirs)} of them with "
              f"a route; {len(unfetched)} runs have no reads yet and were passed over, since a dry run "
              f"fetches nothing. No tool was run.")
        if len(counts) < len(reused):
            print(f"  {len(reused) - len(counts)} reused run(s) did NOT resolve", file=sys.stderr)
            return 1
        return 0

    queries = {}
    for run in pieces:
        for s in pieces[run].values():
            queries.setdefault(R.seq_id(s), s)
    hits = T.place(queries, a.work / "place" / "batches", a, a.work / "place" / "vsearch.log")
    tax = {k: [x.strip() for x in v.split(";")]
           for k, v in R.load_taxonomy(silva["taxonomy"],
                                       {t_ for q in queries for t_, _ in hits.get(q, [])}).items()}

    data = make_data(runs, counts, adirs, rdirs, found, pieces, sm_tax, hits, tax, sylph, a, ctx)
    levels, _, joiner = T.build(runs, data, t, m, ctx)
    calls = survey_calls(levels, runs, joiner, data)
    changed = [c for c in calls if c["e5_changed"] == "yes"]
    print(f"{len(levels)} level rows, {len(calls)} calls, {len(changed)} where E5's lab part mattered")
    meta = {"made": T.now(), "minimap2": ctx["minimap2"], "refs_md5": ctx["refs_md5"], "t": t, "m": m,
            "reused": sum(1 for r in runs if r["run"] in sources)}
    write_outputs(a.out, runs, levels, calls, meta)
    return levels, calls


if __name__ == "__main__":
    res = main()
    sys.exit(res if isinstance(res, int) else 0)
