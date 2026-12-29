#!/usr/bin/env python3
"""Checks `scripts/make_phase0_runs.py`: the survey's runs table in Phase 0's shape.

The point of the table is that Phase 0's code reads it, so the first check is Phase 0's own
`read_runs`. The rest check that the script only moved values across and invented none, and that it
refuses a runs table it should not accept.

  python3 tests/check_phase0_runs.py
"""
import csv
import importlib.util
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "phase0" / "scripts"))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


M = load("make_phase0_runs", ROOT / "scripts" / "make_phase0_runs.py")
SURVEY = ROOT / "survey"
fails = []


def ok(cond, what):
    print(("  ok   " if cond else "  FAIL ") + what)
    if not cond:
        fails.append(what)


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, rows, cols):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


print("1. the table Phase 0's code reads")
rows = M.build(SURVEY)
ok(len(rows) == 704, f"704 rows (got {len(rows)})")
ok(len({r['run'] for r in rows}) == len(rows), "every run appears once")

try:
    import run_t1
    have_phase0 = True
except ImportError:
    have_phase0 = False
    print("  -- Phase 0's checkout is not here; its reader is not run")

if have_phase0:
    ok(M.run_cols() == run_t1.RUN_COLS, "the columns come from Phase 0, so they cannot drift")
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "runs.tsv"
        write_tsv(p, rows, M.run_cols())
        try:
            checked = run_t1.read_runs(p)
            ok(len(checked) == 704, f"Phase 0's read_runs accepts all 704 ({len(checked)})")
        except ValueError as e:
            ok(False, f"Phase 0's read_runs refuses it: {e}")

print("\n2. the values come from units.tsv, not from the script")
units = {u["run"]: u for u in read_tsv(SURVEY / "units.tsv")}
by_run = {r["run"]: r for r in rows}
ok(set(by_run) == set(units), "the same runs as units.tsv")
bad = [(c, r) for r in by_run for c in M.FROM_UNITS if by_run[r][c] != units[r][c]]
ok(not bad, f"every carried column equals units.tsv ({len(bad)} differ)")
ok(all(r["scored"] == "yes" for r in rows), "scored is yes for every run (2.5: the survey scores every unit)")
ok(all(r["control_id"] == "" for r in rows), "control_id is empty: survey runs are not Phase 0's controls")

print("\n3. the survey's reuse is carried in note, not in Phase 0's reuse column")
sruns = {r["run"]: r for r in read_tsv(SURVEY / "runs.tsv") if r.get("in_survey") == "yes"}
ok(all(r["reuse"] == "" for r in rows), "Phase 0's reuse is empty throughout (it means stage 0a, not this)")
full = [r for r in rows if sruns[r["run"]]["reuse"] == "full"]
mapping = [r for r in rows if sruns[r["run"]]["reuse"] == "mapping"]
ok(len(full) == 143 and len(mapping) == 10, f"143 full and 10 mapping (got {len(full)} and {len(mapping)})")
ok(all("outputs are reused" in r["note"] for r in full), "every reused run says so in note")
ok(all("in full" in r["note"] for r in mapping), "every JGI metatranscriptome says it is processed in full")
ok(all(r["note"] == "" for r in rows if sruns[r["run"]]["reuse"] == ""), "the other 551 have an empty note")

print("\n4. the combinations Phase 0 requires")
combos = {(r["kind"], r["platform"], r["route"]) for r in rows}
want = {("DNA", "short", "ssu+singlem"), ("RNA", "short", "ssu"), ("DNA", "hifi", "none")}
ok(combos == want, f"kind/platform/route are only the three Phase 0 allows ({sorted(combos)})")
ok(all((r["prep"] == "dna") == (r["kind"] == "DNA") for r in rows), "prep is dna exactly when the kind is DNA")
ok(all(r["layout"] in ("PAIRED", "SINGLE") for r in rows), "layout is PAIRED or SINGLE")
units_of = {}
for r in rows:
    units_of.setdefault(r["unit"], []).append(r)
bad = [u for u, rs in units_of.items() if len({(x["scored"], x["isolate"]) for x in rs}) > 1]
ok(not bad, f"every unit's runs agree on scored and isolate ({len(bad)} do not)")
ok(len(units_of) == 74, f"74 units (got {len(units_of)})")

print("\n5. it refuses a table it should not accept")
with tempfile.TemporaryDirectory() as d:
    s = Path(d)
    ucols = list(read_tsv(SURVEY / "units.tsv")[0])
    rcols = list(read_tsv(SURVEY / "runs.tsv")[0])
    u3 = [dict(units[k]) for k in list(units)[:3]]
    r3 = [dict(sruns[k]) for k in list(units)[:3]]

    write_tsv(s / "units.tsv", u3, ucols)
    write_tsv(s / "runs.tsv", r3, rcols)
    try:
        M.build(s)
        ok(True, "a matching pair of tables builds")
    except SystemExit as e:
        ok(False, f"a matching pair should build: {e}")

    write_tsv(s / "runs.tsv", r3[:2], rcols)
    try:
        M.build(s)
        ok(False, "a run missing from runs.tsv should stop it")
    except SystemExit as e:
        ok("only in units" in str(e), f"a run missing from runs.tsv stops it ({str(e)[:40]}...)")

    r3[2]["reuse"] = "partly"
    write_tsv(s / "runs.tsv", r3, rcols)
    try:
        M.build(s)
        ok(False, "an unknown reuse value should stop it")
    except SystemExit as e:
        ok("2.5 does not define" in str(e), "an unknown reuse value stops it")

print()
if fails:
    print(f"{len(fails)} FAILED")
    for f in fails:
        print("  - " + f)
    sys.exit(1)
print("all checks passed")
