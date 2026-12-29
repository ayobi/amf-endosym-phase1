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


def put_assign(base, d, run, md5, iset="full", finished="2026-11-25 17:54 UTC"):
    p = base / d / "assign" / run
    p.mkdir(parents=True, exist_ok=True)
    (p / "assign.json").write_text(json.dumps(
        {"made_by": "assign_reads.py v0.3", "finished": finished,
         "index": {"dir": f"/x/index/{iset}", "set": iset, "refs_md5": md5, "bp": 1359069380}}))


def put_route(base, d, run):
    p = base / d / "route" / run
    p.mkdir(parents=True, exist_ok=True)
    (p / "route.json").write_text(json.dumps({"made_by": "run_t1.py", "singlem": False}))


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
        home = ["t3", "t4", "t1_entry10", "stage0a_entry10"][i % 4]
        put_assign(base, home, r["run"], E10)
        put_assign(base, "t1", r["run"], OLD, finished="2026-11-23 14:05 UTC")
        if i % 7 == 0:
            put_assign(base, "t2", r["run"], T2, iset="t2", finished="2026-11-25 23:06 UTC")
        if r["route"] != "none":
            put_route(base, home, r["run"])

    assign, route = M.scan_assign(base), M.scan_route(base)
    ok(M.canonical_md5(assign) == E10, "the index comes from t1_entry10 when none is given")
    rows, bad = M.resolve(runs, assign, route, E10)
    ok(not bad and len(rows) == 143, f"all 143 resolve ({len(rows)} rows, {len(bad)} bad)")
    ok(all(r["assign_md5"] == E10 for r in rows), "every chosen assign is entry 10's index")
    ok(not any(r["assign_dir"] in ("t1", "t2", "stage0a") for r in rows),
       "none is taken from t1, t2 or stage0a, though every run has a t1 one")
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

    # a run with a good assign but no route at all is unusable too, not silently route-less
    victim = [r["run"] for r in runs if r["route"] != "none"][5]
    import shutil
    shutil.rmtree(base / "t1_entry10" / "route" / victim)
    _, bad2 = M.resolve(runs, M.scan_assign(base), M.scan_route(base), E10)
    ok(victim in {b[0] for b in bad2}, "a run with assign but no route is reported, not written route-less")

print("\n4. route and assign may come from different directories")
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
