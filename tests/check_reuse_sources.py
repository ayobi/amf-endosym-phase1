#!/usr/bin/env python3
"""Checks `scripts/make_reuse_sources.py` against a made-up Phase 0 work directory.

The real one cannot be in a test, so the tree here is built to match what Phase 0's actually holds:
the same 143 runs, the same directories, and the same three kinds of unusable source (the v0.1 index,
the t2 set, and a run with no assign at all).

  python3 tests/check_reuse_sources.py
"""
import csv
import importlib.util
import json
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


M = load("make_reuse_sources", ROOT / "scripts" / "make_reuse_sources.py")
SURVEY = ROOT / "survey"
E10, OLD, T2 = "a2788e50287328b5ff926d49191ebe3e", "ecbdc1bd4f9f45a45af3d49dd6585468", "6452333ffcd096b1"
fails = []


def ok(cond, what):
    print(("  ok   " if cond else "  FAIL ") + what)
    if not cond:
        fails.append(what)


def put_assign(base, d, run, md5, iset="full", finished="2026-11-25 17:54 UTC", pieces=False, weighted=False):
    p = base / d / "assign" / run
    p.mkdir(parents=True, exist_ok=True)
    name = f"{run}_pieces.fastq.gz" if pieces else f"{run}_1.fastq.gz"
    (p / "assign.json").write_text(json.dumps(
        {"made_by": "assign_reads.py v0.3", "finished": finished,
         "inputs": [{"path": f"/gone/{run}/{name}", "bytes": 1}],
         "index": {"dir": f"/x/index/{iset}", "set": iset, "refs_md5": md5, "bp": 1359069380}}))
    if weighted:
        (p / "weighted_counts.tsv").write_text("lineage\tn\n")


def put_sylph(base, d, run):
    p = base / d / "sylph"
    p.mkdir(parents=True, exist_ok=True)
    (p / f"{run}.tsv").write_text("Genome_file\tAdjusted_ANI\n")


def put_route(base, d, run, pieces=False):
    p = base / d / "route" / run
    p.mkdir(parents=True, exist_ok=True)
    (p / "route.json").write_text(json.dumps({"made_by": "run_t1.py", "singlem": False}))
    stem = f"{run}_pieces" if pieces else f"{run}_1"
    (p / f"{stem}.ssuplex.json").write_text("{}")


runs = M.reused_runs(SURVEY)
print("1. the runs 2.5 reuses")
ok(len(runs) == 143, f"143 reused runs (got {len(runs)})")
hifi = [r for r in runs if r["route"] == "none"]
ok(len(hifi) == 1, f"one of them is HiFi with no route (got {len(hifi)})")

print("\n2. a work directory shaped like Phase 0's")
with tempfile.TemporaryDirectory() as d:
    base = Path(d)
    # Spread the runs over the directories the real one uses, every run also under a pre-entry-10 dir
    # where Phase 0 has one, so the script has to choose by the index and not by what it finds first.
    for i, r in enumerate(runs):
        home = ["t3", "t1_entry10", "stage0a_entry10"][i % 3]
        put_assign(base, home, r["run"], E10)
        put_assign(base, "t1", r["run"], OLD, finished="2026-11-23 14:05 UTC")
        if i % 7 == 0:
            put_assign(base, "t2", r["run"], T2, iset="t2", finished="2026-11-25 23:06 UTC")
        # T4 assigned the same runs from Logan unitigs, later than every other test. It must not win.
        put_assign(base, "t4", r["run"], E10, finished="2026-12-01 04:47 UTC", pieces=True, weighted=True)
        if r["route"] != "none":
            put_route(base, home, r["run"])
        if i % 11:                      # most have a cached sylph profile; some do not
            put_sylph(base, home, r["run"])
        put_sylph(base, "t1", r["run"])  # a pre-entry-10 profile, which must not be taken

    assign, route = M.scan_assign(base), M.scan_route(base)
    sylph = M.scan_sylph(base)
    ok(M.canonical_md5(assign) == E10, "the index comes from t1_entry10 when none is given")
    rows, bad = M.resolve(runs, assign, route, E10, sylph)
    ok(not bad and len(rows) == 143, f"all 143 resolve ({len(rows)} rows, {len(bad)} bad)")
    ok(all(r["assign_md5"] == E10 for r in rows), "every chosen assign is entry 10's index")
    ok(not any(r["assign_dir"] in ("t1", "t2", "stage0a") for r in rows),
       "none is taken from t1, t2 or stage0a, though every run has a t1 one")
    ok(not any(r["assign_dir"] == "t4" for r in rows),
       "none is taken from t4, though its entry-10 assign is the newest of all")
    ok(all(r["inputs_present"] == "no" for r in rows), "it records that the reads are gone")
    withs = [r for r in rows if r["sylph_dir"]]
    ok(all(r["sylph_dir"] == r["assign_dir"] for r in withs),
       "a sylph profile is taken from the run's own assign directory")
    ok(not any(r["sylph_dir"] == "t1" for r in rows), "a pre-entry-10 sylph profile is never taken")
    nosyl = [r for r in rows if not r["sylph_dir"]]
    ok(len(nosyl) == len([i for i in range(len(runs)) if not i % 11]) and
       all("sylph_ani stays empty" in r["note"] for r in nosyl),
       f"a run with no profile still resolves, with the reason recorded ({len(nosyl)} of them)")
    h = [r for r in rows if r["run"] == hifi[0]["run"]][0]
    ok(h["route_dir"] == "" and "HiFi" in h["note"], "the HiFi run takes no route directory and says why")
    ok(all(r["route_dir"] for r in rows if r["run"] != h["run"]), "every other run has a route directory")

print("\n3. it refuses what it cannot reuse")
with tempfile.TemporaryDirectory() as d:
    base = Path(d)
    for r in runs:
        put_assign(base, "t1_entry10", r["run"], E10)
        if r["route"] != "none":
            put_route(base, "t1_entry10", r["run"])
    assign, route = M.scan_assign(base), M.scan_route(base)
    ok(not M.resolve(runs, assign, route, E10)[1], "the clean tree has nothing bad")

    # one run demoted to the old index only, one to the t2 set only, one with no assign at all
    victims = [r["run"] for r in runs if r["route"] != "none"][:3]
    (base / "t1_entry10" / "assign" / victims[0] / "assign.json").unlink()
    put_assign(base, "t1", victims[0], OLD)
    (base / "t1_entry10" / "assign" / victims[1] / "assign.json").unlink()
    put_assign(base, "t2", victims[1], T2, iset="t2")
    (base / "t1_entry10" / "assign" / victims[2] / "assign.json").unlink()
    rows, bad = M.resolve(runs, M.scan_assign(base), M.scan_route(base), E10)
    names = {b[0] for b in bad}
    ok(names == set(victims), f"all three unusable runs are reported, and only those ({len(names)} reported)")
    ok(len(rows) == 140, f"the other 140 still resolve (got {len(rows)})")

    # A run whose only entry-10 assign is piece-derived is NOT reusable. This is the case the pieces
    # filter exists for: where another source also qualifies, PREFER hides a missing filter.
    sole = [r["run"] for r in runs if r["route"] != "none"][8:11]
    for run, kw in zip(sole, ({"pieces": True}, {"weighted": True}, {"pieces": True, "weighted": True})):
        (base / "t1_entry10" / "assign" / run / "assign.json").unlink()
        put_assign(base, "t4", run, E10, finished="2026-12-01 04:47 UTC", **kw)
    _, bad3 = M.resolve(runs, M.scan_assign(base), M.scan_route(base), E10)
    got = {b[0] for b in bad3} & set(sole)
    ok(got == set(sole),
       f"a run whose only entry-10 assign is from Logan unitigs is refused, by name or by "
       f"weighted_counts.tsv ({len(got)} of 3)")
    for run in sole:                                   # put them back for the checks below
        put_assign(base, "t1_entry10", run, E10)

    # A route built from unitigs is no route: its found reads are pieces, not the run's reads.
    pv = [r["run"] for r in runs if r["route"] != "none"][12]
    import shutil as _sh
    _sh.rmtree(base / "t1_entry10" / "route" / pv)
    put_route(base, "t4", pv, pieces=True)
    _, badp = M.resolve(runs, M.scan_assign(base), M.scan_route(base), E10)
    ok(pv in {b[0] for b in badp}, "a run whose only route is from Logan unitigs is refused")
    put_route(base, "t1_entry10", pv)

    # a run with a good assign but no route at all is unusable too, not silently route-less
    victim = [r["run"] for r in runs if r["route"] != "none"][5]
    import shutil
    shutil.rmtree(base / "t1_entry10" / "route" / victim)
    _, bad2 = M.resolve(runs, M.scan_assign(base), M.scan_route(base), E10)
    ok(victim in {b[0] for b in bad2}, "a run with assign but no route is reported, not written route-less")

print("\n4. the choice between equal sources is fixed, not whichever ran last")
with tempfile.TemporaryDirectory() as d:
    base = Path(d)
    r0 = runs[1]
    put_assign(base, "t3", r0["run"], E10, finished="2026-11-26 11:31 UTC")          # newer
    put_assign(base, "t1_entry10", r0["run"], E10, finished="2026-11-25 17:54 UTC")  # older, preferred
    put_route(base, "t3", r0["run"])
    put_route(base, "t1_entry10", r0["run"])
    rows, bad = M.resolve([r0], M.scan_assign(base), M.scan_route(base), E10)
    ok(not bad and rows[0]["assign_dir"] == "t1_entry10",
       f"it takes PREFER's first and not the newest (got {rows[0]['assign_dir'] if rows else 'nothing'})")

print("\n5. route and assign may come from different directories")
with tempfile.TemporaryDirectory() as d:
    base = Path(d)
    r0 = runs[0]
    put_assign(base, "t1_entry10", r0["run"], E10)
    put_route(base, "t3", r0["run"])
    rows, bad = M.resolve([r0], M.scan_assign(base), M.scan_route(base), E10)
    ok(not bad and rows[0]["route_dir"] == "t3" and "route from t3" in rows[0]["note"],
       "it takes the route from elsewhere and records that it did")

print()
if fails:
    print(f"{len(fails)} FAILED")
    for f in fails:
        print("  - " + f)
    sys.exit(1)
print("all checks passed")
