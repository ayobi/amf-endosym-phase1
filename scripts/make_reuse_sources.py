#!/usr/bin/env python3
"""Resolve where each reused run's Phase 0 outputs come from (`survey/reuse_sources.tsv`).

PROTOCOL.md 2.5: 143 survey runs reuse Phase 0's per-run outputs. There are two of those per run and
they do not have the same rule.

- `assign/<run>/assign.json` holds the mapping against the index, which becomes `d["mapped"]`. A source
  for it must match the survey in two ways, and both are read out of the file rather than guessed from
  the directory's name.
  *The index*: `index.set` must be "full" and `index.refs_md5` must be entry 10's. (Phase 0's `t2` is not
  an older full index but a different set, and `t1`/`stage0a` predate entry 10; none may be used.)
  *The input*: the assign must have been made from the run's own reads. T4 assigned the same runs from
  Logan unitigs, and a unitig piece stands for all of a run's reads rather than the first 20,000,000
  spots (PROTOCOL.md section 10, entry 14), so its `reads` — and so N, and so every level — is on another
  scale. 2.5 scopes reuse to T1, T2's kept-in arm and T3 in any case. Such a source is recognised by its
  inputs being `*_pieces.fastq.gz` or by a `weighted_counts.tsv` beside it, not by being called "t4".
- `route/<run>/` holds SSUplex's and SingleM's outputs. Those search their own databases, not the index,
  and `route_view` aligns the found reads again with the current index anyway, so any directory will do.
  A run whose route is "none" (HiFi) has no route directory and does not need one.

Reusing both is what lets a run skip its fetch: with them in place neither the mapping nor the tools
open the FASTQ. A run missing a valid assign source cannot be reused and has to be fetched, so this
script refuses to write a table rather than quietly dropping it.

The table is committed before any survey reads are fetched, as `survey/units.tsv` was (2.2), so the
survey records where each reused run came from instead of rediscovering it at run time.

  python3 scripts/make_reuse_sources.py --base ~/phase0-data [--index-md5 MD5] [--out survey/reuse_sources.tsv]
"""
import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

__version__ = "0.1"

COLS = ["run", "kind", "platform", "assign_dir", "assign_md5", "assign_finished", "inputs_present",
        "route_dir", "sylph_dir", "note"]
CANON = "t1_entry10"          # entry 10's own directory, which defines the index when none is given
# Which directory to take when a run has more than one source that qualifies. They are equivalent
# (same index, same reads, and v0.2 to v0.4 of assign_reads.py count the same; PROTOCOL.md 10, entries
# 10 and 14), so this only has to be fixed and stated rather than clever. It is deliberately not the
# newest: that would follow whichever test happened to run last, which is how T4 got picked at first.
PREFER = ("t1_entry10", "stage0a_entry10", "t3")


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def reused_runs(survey):
    """The runs 2.5 reuses, with the kind and platform units.tsv gives them."""
    units = {u["run"]: u for u in read_tsv(survey / "units.tsv")}
    out = []
    for r in read_tsv(survey / "runs.tsv"):
        if r.get("in_survey") == "yes" and r.get("reuse") == "full":
            u = units.get(r["run"])
            if u is None:
                raise SystemExit(f"{r['run']} is reused but is not in units.tsv")
            out.append({"run": r["run"], "kind": u["kind"], "platform": u["platform"], "route": u["route"]})
    return out


def scan_assign(base):
    """{run: [{dir, md5, set, finished}]} for every assign.json under base, newest first."""
    out = {}
    for p in sorted(base.glob("*/assign/*/assign.json")):
        run = p.parent.name
        try:
            a = json.loads(p.read_text())
        except (OSError, ValueError) as e:
            print(f"  skipped {p}: {e}", file=sys.stderr)
            continue
        ix, inputs = a.get("index") or {}, a.get("inputs", [])
        names = [Path(i.get("path", "")).name for i in inputs]
        present = all(Path(i["path"]).is_file() and Path(i["path"]).stat().st_size == i["bytes"]
                      for i in inputs) if inputs else False
        out.setdefault(run, []).append({
            "dir": p.parts[-4], "md5": ix.get("refs_md5", ""), "set": ix.get("set", ""),
            "finished": a.get("finished", ""), "present": present,
            "pieces": any("_pieces" in n for n in names) or (p.parent / "weighted_counts.tsv").exists()})
    for v in out.values():
        v.sort(key=lambda x: (PREFER.index(x["dir"]) if x["dir"] in PREFER else len(PREFER), x["dir"]))
    return out


def scan_route(base):
    """{run: [dir]} for every finished route directory under base."""
    out = {}
    for p in sorted(base.glob("*/route/*/route.json")):
        # A route built from Logan unitigs is out for the same reason its assign is: the reads SSUplex
        # and SingleM were given are pieces, so the found reads and their positions are not the run's.
        # T4 and T5 both have such directories. Recognised by their files, not by the directory's name.
        if any("_pieces" in f.name for f in p.parent.iterdir()):
            continue
        out.setdefault(p.parent.name, []).append(p.parts[-4])
    return out


def scan_sylph(base):
    """{run: [dir]} for every cached sylph profile under base.

    `sylph()` runs on the run's reads unless its tsv is already there, so a reused run needs the tsv or
    it needs reads that no longer exist. Unlike an assign, a sylph tsv does not record the database it
    was profiled against, and the syldb path was the same across index versions, so there is nothing in
    the artefact to check: only directories that qualified for an assign are taken, and which one is
    recorded. A run with none keeps an empty `sylph_ani`, as T4's runs do (`run_t4.py`), which changes no
    call -- Phase 0's PROTOCOL.md section 10 lists sylph as "reported as a cross-check, does not change
    calls", and `call_lineages.py` never reads it.
    """
    out = {}
    for p in sorted(base.glob("*/sylph/*.tsv")):
        out.setdefault(p.stem, []).append(p.parts[-3])
    return out


def canonical_md5(assign, want=None):
    """Entry 10's index. Given one, use it; otherwise take the one t1_entry10's own runs were built with."""
    if want:
        return want
    seen = {a["md5"] for v in assign.values() for a in v
            if a["dir"] == CANON and a["set"] == "full" and a["md5"] and not a["pieces"]}
    if len(seen) == 1:
        return seen.pop()
    if not seen:
        raise SystemExit(f"no full-index assign.json under {CANON}/; give --index-md5")
    raise SystemExit(f"{CANON}/ has more than one index ({sorted(seen)}); give --index-md5")


def resolve(runs, assign, route, md5, sylph=None):
    """A source for each run, and the runs that have none."""
    sylph = sylph or {}
    rows, bad = [], []
    for r in runs:
        good = [a for a in assign.get(r["run"], [])
                if a["md5"] == md5 and a["set"] == "full" and not a["pieces"]]
        if not good:
            had = {(a["dir"], "pieces" if a["pieces"] else a["set"], a["md5"][:8])
                   for a in assign.get(r["run"], [])}
            bad.append((r["run"], sorted(had) or "nothing"))
            continue
        a = good[0]
        dirs = route.get(r["run"], [])
        if r["route"] == "none":
            rdir, note = "", "no route: HiFi is mapped lineages only (4.1)"
        elif not dirs:
            rdir, note = "", "NO ROUTE DIRECTORY"
            bad.append((r["run"], "assign but no route"))
            continue
        else:
            rdir = a["dir"] if a["dir"] in dirs else dirs[0]
            note = "" if rdir == a["dir"] else f"route from {rdir}, assign from {a['dir']}"
        # sylph: the run's own assign directory first, then PREFER's order; nothing else is taken, and
        # nothing is required, since an absent profile only empties a reported column.
        cand = [d for d in sylph.get(r["run"], []) if d == a["dir"] or d in PREFER]
        cand.sort(key=lambda d: (d != a["dir"], PREFER.index(d) if d in PREFER else len(PREFER)))
        sdir = cand[0] if cand else ""
        if not sdir:
            note = "; ".join(x for x in (note, "no sylph profile: sylph_ani stays empty, as in T4") if x)
        rows.append({"run": r["run"], "kind": r["kind"], "platform": r["platform"], "assign_dir": a["dir"],
                     "assign_md5": a["md5"], "assign_finished": a["finished"],
                     "inputs_present": "yes" if a["present"] else "no", "route_dir": rdir,
                     "sylph_dir": sdir, "note": note})
    return rows, bad


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", type=Path, default=Path.home() / "phase0-data",
                    help="Phase 0's work directory (default ~/phase0-data)")
    ap.add_argument("--survey", type=Path, default=ROOT / "survey")
    ap.add_argument("--out", type=Path, default=ROOT / "survey" / "reuse_sources.tsv")
    ap.add_argument("--index-md5", default=None, help="entry 10's refs_md5; taken from t1_entry10 if not given")
    a = ap.parse_args(argv)

    if not a.base.is_dir():
        raise SystemExit(f"{a.base} is not there; give --base")
    runs = reused_runs(a.survey)
    assign, route, sylph = scan_assign(a.base), scan_route(a.base), scan_sylph(a.base)
    md5 = canonical_md5(assign, a.index_md5)
    print(f"entry 10's index: {md5}")
    rows, bad = resolve(runs, assign, route, md5, sylph)

    by_dir = {}
    for r in rows:
        by_dir[r["assign_dir"]] = by_dir.get(r["assign_dir"], 0) + 1
    for d, n in sorted(by_dir.items()):
        print(f"  {d:20} {n}")
    split = [r for r in rows if r["note"].startswith("route from")]
    if split:
        print(f"  ({len(split)} take their route and assign from different directories)")
    skipped = sorted({a["dir"] for v in assign.values() for a in v if a["pieces"]})
    if skipped:
        print(f"  (not used, assigned from Logan unitigs and not from the run's reads: {', '.join(skipped)})")
    nosyl = [r for r in rows if not r["sylph_dir"]]
    if nosyl:
        print(f"  ({len(nosyl)} have no cached sylph profile; their sylph_ani stays empty, which changes "
              f"no call -- Phase 0 section 10)")
    gone = [r for r in rows if r["inputs_present"] == "no"]
    if gone:
        print(f"\n{len(gone)} of {len(rows)} no longer have the reads they were assigned from. Phase 0's "
              f"`assigned()` checks for them, so the survey needs its own (see the deviations entry).")

    if bad:
        print(f"\n{len(bad)} of {len(runs)} runs cannot be reused and would have to be fetched:", file=sys.stderr)
        for run, had in bad[:10]:
            print(f"  {run}: {had}", file=sys.stderr)
        raise SystemExit("no table written")

    tmp = a.out.with_suffix(a.out.suffix + ".part")
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(a.out)
    print(f"\n{len(rows)} of {len(runs)} reusable -> {a.out}")
    return rows


if __name__ == "__main__":
    main()
