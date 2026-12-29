#!/usr/bin/env python3
"""Checks `scripts/run_survey.py` as far as it can be checked without minimap2, VSEARCH or sylph.

The tools cannot run here, so what is checked is everything around them: that the `ctx` the survey
builds is still exactly the one Phase 0's `run_t1` builds (both are dict literals, so both are read
out of the source), that the calls loop pairs units and lineages as `build` does and reports where
E5's lab part mattered, that t and m are checked against 2.5's pinned pair, and that sylph falls back
to an empty profile only when there is neither a cached one nor reads.

The real check of the pipeline is stage 1b on three Phase 0 runs, which has to run on the server.

  python3 tests/check_run_survey.py
"""
import ast
import importlib.util
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "phase0" / "scripts"))
sys.path.insert(0, str(ROOT / "scripts"))
fails = []


def ok(cond, what):
    print(("  ok   " if cond else "  FAIL ") + what)
    if not cond:
        fails.append(what)


def ctx_keys(path, func=None):
    """The keys of the `ctx = {...}` literal in a script, read from its source."""
    tree = ast.parse(Path(path).read_text())
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                and isinstance(node.targets[0], ast.Name) and node.targets[0].id == "ctx" \
                and isinstance(node.value, ast.Dict):
            found.append({k.value for k in node.value.keys if isinstance(k, ast.Constant)})
    return found


print("1. the ctx the survey builds is Phase 0's")
mine = ctx_keys(ROOT / "scripts" / "run_survey.py")
theirs = ctx_keys(ROOT / "phase0" / "scripts" / "run_t1.py")
ok(len(mine) == 1 and len(theirs) == 1, f"one ctx literal in each ({len(mine)} here, {len(theirs)} in run_t1)")
if len(mine) == 1 and len(theirs) == 1:
    ok(mine[0] == theirs[0],
       f"the same keys (only here: {sorted(mine[0] - theirs[0])}; only in run_t1: {sorted(theirs[0] - mine[0])})")

print("\n2. it imports Phase 0's modules under Phase 0's own names")
src = (ROOT / "scripts" / "run_survey.py").read_text()
for alias, mod in (("AR", "assign_reads"), ("C", "call_lineages"), ("R", "rescore_stage0a_m"),
                   ("M2", "run_stage0a_m"), ("T", "run_t1")):
    ok(f"import {mod} as {alias}" in src, f"{mod} as {alias}, as run_t1 names it")

# Importing run_survey needs Phase 0's modules, which need no tools at import time.
spec = importlib.util.spec_from_file_location("run_survey", ROOT / "scripts" / "run_survey.py")
RS = importlib.util.module_from_spec(spec)
spec.loader.exec_module(RS)
print("\n3. it imports")
ok(True, "run_survey imports with Phase 0's checkout in place")

print("\n4. the calls loop")


def rec(unit, lineage, level, fraction, isolate, lab, source="route", n=1000, reads=1_000_000):
    return {"run": f"{unit}-{lineage}-{level}-{isolate}", "unit": unit, "kind": "DNA", "prep": "dna",
            "lab": lab, "isolate": isolate, "bioproject": "P1", "year": "2020", "lineage": lineage,
            "source": source, "n": n, "reads": reads, "fungal": 500_000, "fraction": fraction,
            "level": level, "informative": True, "scored": "yes"}


class FakeJoiner:
    members = {"Burkholderia+Paraburkholderia": ["Burkholderia", "Paraburkholderia"]}


levels = [rec("U1", "CaGg", "present", 0.01, "iso1", "labA", source="mapped"),
          rec("U2", "CaGg", "present", 0.012, "iso2", "labA", source="mapped"),
          rec("U1", "Burkholderia+Paraburkholderia", "present", 0.02, "iso1", "labA"),
          rec("U2", "Burkholderia+Paraburkholderia", "absent", 0.0, "iso2", "labA"),
          # Only U1 has records for this one, so U2 must get no call for it.
          rec("U1", "Mycoavidus", "present", 0.03, "iso1", "labA", source="mapped")]
runs = [{"run": r["run"], "unit": r["unit"], "isolate": r["isolate"], "scored": "yes"} for r in levels]
data = {r["run"]: {"placements": defaultdict(Counter)} for r in levels}

calls = RS.survey_calls(levels, runs, FakeJoiner(), data)
pairs = {(c["unit"], c["lineage"]) for c in calls}
ok(pairs == {("U1", "CaGg"), ("U2", "CaGg"), ("U1", "Burkholderia+Paraburkholderia"),
             ("U2", "Burkholderia+Paraburkholderia"), ("U1", "Mycoavidus")},
   f"a call for every unit and lineage that has records, and only those ({len(calls)})")
ok(("U2", "Mycoavidus") not in pairs,
   "a unit with no record for a lineage gets no call for it, not one built from another unit's rows")
ok(all("phase0_call" in c and "e5_changed" in c for c in calls),
   "every call carries Phase 0's call beside the survey's, and whether E5's part mattered")
ok(all(c["members"] for c in calls if c["lineage"].startswith("Burkholderia")),
   "a joined route lineage reports the genera it was joined from")
ok(not any(c["members"] for c in calls if c["source"] == "mapped"),
   "a mapped lineage reports no members")
only_u1 = [c for c in RS.survey_calls([x for x in levels if x["unit"] == "U1"],
                                      [r for r in runs if r["unit"] == "U1"], FakeJoiner(), data)]
ok({c["unit"] for c in only_u1} == {"U1"}, "a unit with no records for a lineage gets no call for it")

print("\n5. t and m are checked against the pinned pair")


class A:
    pass


a = A()
with tempfile.TemporaryDirectory() as d:
    a.phase0_repo = Path(d)
    real = RS.T.stage_values
    try:
        got = real(ROOT / "phase0" / "stage0a")
        ok(got == (RS.T_PINNED, RS.M_PINNED),
           f"the pinned pair is what Phase 0's committed files actually give ({got!r})")
    except (OSError, RuntimeError) as e:
        ok(False, f"Phase 0's stage0a should be readable: {e}")
    RS.T.stage_values = lambda _: (0.5, 0.5)
    try:
        RS.stage_values(a)
        ok(False, "a different t and m should stop it")
    except RuntimeError as e:
        ok("not the pinned" in str(e), "a different t and m stops it, naming both pairs")
    RS.T.stage_values = lambda _: (RS.T_PINNED, RS.M_PINNED)
    try:
        ok(RS.stage_values(a) == (RS.T_PINNED, RS.M_PINNED), "the pinned pair passes")
    except RuntimeError as e:
        ok(False, f"the pinned pair should pass: {e}")
    RS.T.stage_values = real

print("\n6. the sylph fallback")
with tempfile.TemporaryDirectory() as d:
    # phase0 and work are kept apart, so an empty sylph_dir cannot land on a path that happens to
    # resolve to the work tree and mask a missing check.
    phase0, work = Path(d) / "phase0", Path(d) / "work"
    (work / "sylph").mkdir(parents=True)
    (phase0 / "t3" / "sylph").mkdir(parents=True)
    (phase0 / "t3" / "sylph" / "SRR1.tsv").write_text("x")
    (phase0 / "sylph").mkdir(parents=True)
    (phase0 / "sylph" / "SRR2.tsv").write_text("x")        # what an empty sylph_dir would reach
    ok(RS.sylph_source({"sylph_dir": "t3"}, phase0, work, "SRR1"), "a named profile is linked in")
    ok((work / "sylph" / "SRR1.tsv").is_symlink(), "it is a link, not a copy")
    ok(not RS.sylph_source({"sylph_dir": ""}, phase0, work, "SRR2"),
       "an empty sylph_dir gets none, even where that path would reach a file")
    ok(not RS.sylph_source({"sylph_dir": "t3"}, phase0, work, "SRR3"),
       "a named profile that is not there gets none")
    ok(not RS.sylph_source(None, phase0, work, "SRR4"), "a run that is not reused gets none")

print()
if fails:
    print(f"{len(fails)} FAILED")
    for f in fails:
        print("  - " + f)
    sys.exit(1)
print("all checks passed")
