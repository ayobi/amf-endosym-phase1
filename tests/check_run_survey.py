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
import json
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

print("\n7. the tables it writes")


def level(run, unit, lineage, source="route", n=5, level_="present"):
    return {"run": run, "unit": unit, "kind": "DNA", "prep": "dna", "bioproject": "P1", "lineage": lineage,
            "source": source, "n": n, "N": 1.234567, "fraction": 0.00012345, "level": level_,
            "informative": True, "cross_talk": False, "spread": 0.75, "spread_cap": False,
            "reads": 1_000_000, "fungal": 500_000, "split_reads": 0, "sylph_ani": 98.7654}


with tempfile.TemporaryDirectory() as d:
    out = Path(d) / "survey"
    lv = [level("SRR1", "U1", "CaGg", "mapped"), level("SRR2", "U2", "CaGg", "mapped", level_="absent")]
    cl = [{"unit": "U1", "scored": "yes", "lineage": "CaGg", "source": "mapped", "category": "known",
           "call": "resident", "basis": "E1 and E2 (DNA runs)", "signal": True, "informative_runs": 1,
           "present_runs": 1, "low_runs": 0, "e1": True, "e2": True, "e5": True, "members": "",
           "placements": "", "e5_changed": "yes", "phase0_call": "contaminant",
           "phase0_basis": "E5 fails: present at a similar level in other isolates"}]
    meta = {"made": "2026-12-29 03:00 UTC", "minimap2": "2.31-r1256", "refs_md5": "a2788e50", "t": 0.00094,
            "m": 0.0014, "reused": 2}
    written = RS.write_outputs(out, [{"unit": "U1"}, {"unit": "U2"}], lv, cl, meta, log=lambda *_: None)

    head = (out / "levels.tsv").read_text().split("\n")[0].split("\t")
    ok(head == RS.T.LEVEL_COLS, "levels.tsv uses Phase 0's own LEVEL_COLS, in its order")
    phase0_head = (ROOT / "phase0" / "t1" / "levels_entry10.tsv").read_text().split("\n")[0].split("\t")
    ok(head == phase0_head,
       f"its header matches Phase 0's committed levels_entry10.tsv, so stage 1b can compare row for row")
    body = (out / "levels.tsv").read_text().split("\n")[1].split("\t")
    row = dict(zip(head, body))
    ok(row["informative"] == "yes" and row["cross_talk"] == "no", "booleans are written as yes and no")
    ok(row["fungal_reads"] == "500000", "fungal is written under Phase 0's fungal_reads name")
    ok(row["sylph_ani"] == "98.77" and row["spread"] == "0.75", "sylph_ani and spread keep Phase 0's 2 places")

    chead = (out / "calls.tsv").read_text().split("\n")[0].split("\t")
    ok(chead[:len(RS.T.CALL_COLS)] == list(RS.T.CALL_COLS),
       "calls.tsv starts with Phase 0's own CALL_COLS, in its order")
    ok(chead[len(RS.T.CALL_COLS):] == ["e5_changed", "phase0_call", "phase0_basis"],
       "and adds only the three the survey needs for 4.3")
    crow = dict(zip(chead, (out / "calls.tsv").read_text().split("\n")[1].split("\t")))
    ok(crow["e1"] == "yes" and crow["signal"] == "yes", "the call's booleans are yes and no too")

    md = (out / "SURVEY.md").read_text()

    def section(name):
        """The lines under one heading, so a claim about it cannot be satisfied by another section."""
        body = md.split(f"## {name}", 1)
        return body[1].split("\n## ", 1)[0] if len(body) > 1 else ""

    res = section("Called resident")
    ok("U1 - CaGg" in res and "E1 and E2" in res,
       "the resident section lists what was called resident, with its basis")
    e5 = section("Where E5's lab part mattered (4.3)")
    ok("would call it contaminant" in e5,
       "the E5 section gives Phase 0's answer beside the survey's")
    ok("resident" in section("Calls"), "the counts table names each call")
    ok(not list(out.glob("*.part")), "no .part file is left behind")
    ok(set(written) == {"levels.tsv", "calls.tsv", "SURVEY.md"}, "it writes exactly the three tables")

print("\n8. one run at a time, and the reads go before the next fetch")


class Args:
    def __init__(self, work, phase0, **kw):
        self.work, self.phase0 = work, phase0
        self.dry_run, self.keep_reads, self.platform, self.threads = False, False, "short", 2
        self.__dict__.update(kw)


def streaming(keep_reads=False, fail_on=None, no_cached_sylph=False):
    """Drive per_run over three runs -- two fetched, one reused -- with every tool stubbed out."""
    d = tempfile.mkdtemp()
    work, phase0 = Path(d) / "work", Path(d) / "phase0"
    for sub in RS.SUBDIRS:
        (work / sub).mkdir(parents=True, exist_ok=True)
    (phase0 / "t3" / "sylph").mkdir(parents=True)
    if not no_cached_sylph:
        (phase0 / "t3" / "sylph" / "R3.tsv").write_text("x")
    (phase0 / "t3" / "route" / "R3").mkdir(parents=True)
    (phase0 / "t3" / "route" / "R3" / "route.json").write_text("{}")

    runs = [{"run": "R1", "platform": "short", "route": "ssu", "kind": "RNA"},
            {"run": "R2", "platform": "short", "route": "ssu", "kind": "RNA"},
            {"run": "R3", "platform": "short", "route": "ssu", "kind": "RNA"}]
    sources = {"R3": {"assign_dir": "t3", "route_dir": "t3", "sylph_dir": "t3"}}
    events = []

    def fake_fetch(run, reads, spots, args):
        events.append(("fetch", run))
        (reads / run).mkdir(parents=True, exist_ok=True)
        (reads / run / f"{run}_1.fastq.gz").write_bytes(b"x" * 10)
        (reads / run / "fetch.json").write_text(json.dumps({"files": [f"{run}_1.fastq.gz"]}))

    def fake_route(r, files, src, view, args, db, ctx):
        events.append(("route", r["run"]))
        if fail_on == r["run"]:
            raise RuntimeError("route blew up")
        view.mkdir(parents=True, exist_ok=True)
        (view / "route.json").write_text("{}")

    saved = (RS.T.fetch, RS.T.assign, RS.T.route_view, RS.T.routed_found, RS.R.ssu_sequences,
             RS.T.singlem_taxonomies, RS.T.sylph, RS.SA.assigned)
    RS.T.fetch = fake_fetch
    RS.T.assign = lambda run, f, adir, plat, args: events.append(("assign", run))
    RS.T.route_view = fake_route
    RS.T.routed_found = lambda r, rdir: {}
    RS.R.ssu_sequences = lambda rdir, keys: {}
    RS.T.singlem_taxonomies = lambda rdir, keys: {}
    RS.T.sylph = lambda files, out, args, ctx: events.append(("sylph", out.stem)) or {}
    def fake_assigned(adir, plat, ctx, rsrc=None, dna=False, route_none=False):
        """A fetched run's mates exist; a reused run's are named but gone, as 2.5 describes."""
        run = adir.name
        if run in sources:
            return [(work / "gone" / run / f"{run}_1.fastq.gz", 1000)], {}
        return [(work / "reads" / run / f"{run}_1.fastq.gz", 1000)], {}

    RS.SA.assigned = fake_assigned
    try:
        args = Args(work, phase0, keep_reads=keep_reads)
        res = RS.per_run(runs, sources, args, {}, {}, log=lambda *_: None)
    finally:
        (RS.T.fetch, RS.T.assign, RS.T.route_view, RS.T.routed_found, RS.R.ssu_sequences,
         RS.T.singlem_taxonomies, RS.T.sylph, RS.SA.assigned) = saved
    return events, res, work


events, res, work = streaming()
fetched = [r for k, r in events if k == "fetch"]
ok(fetched and "R3" not in fetched, f"the reused run is never fetched (fetched {fetched})")
ok(sorted(fetched) == ["R1", "R2"], "both new runs are fetched")
ok(not (work / "reads" / "R1").exists() and not (work / "reads" / "R2").exists(),
   "each fetched run's reads are deleted once it is routed")
ok([k for k, _ in events].count("sylph") >= 2, "sylph runs for the fetched runs, before their reads go")
i_r2_fetch = events.index(("fetch", "R2"))
i_r1_route = events.index(("route", "R1"))
ok(i_r2_fetch < i_r1_route, "the next run is fetched while the current one is still being routed")
ok(not res[-1], f"no failures ({res[-1]})")

events, res, work = streaming(keep_reads=True)
ok((work / "reads" / "R1").exists(), "--keep-reads keeps them")

# The case the restructure nearly broke: a reused run whose reads are named but gone and which has no
# cached profile keeps an empty one, rather than sylph being run on files that are not there.
events, res, work = streaming(no_cached_sylph=True)
ok(("sylph", "R3") not in events and ("sylph", "?") not in [e for e in events if e[1] == "R3"],
   "a reused run with no cached profile does not have sylph run on its missing reads")
ok(res[7].get("R3") == {}, "it keeps an empty profile instead")

events, res, work = streaming(fail_on="R2")
ok(any("R2" in f for f in res[-1]) and len(res[-1]) == 1, "a run that fails is reported, and only it")
ok("R2" not in res[3], "a failed run is not left with a route directory in the result")
ok(("route", "R3") in events, "the runs after it are still done")

print()
if fails:
    print(f"{len(fails)} FAILED")
    for f in fails:
        print("  - " + f)
    sys.exit(1)
print("all checks passed")
