#!/usr/bin/env python3
"""Stage 1b (PROTOCOL.md section 7): the survey gives the same numbers as Phase 0.

Two checks, which can run separately.

**The calls** (`--part calls`, the default). Every call Phase 0 made, rebuilt from its committed tables with
the survey's caller (`survey_caller.py`: the survey's list of known clades, and E5's lab part dropped for a
known clade), must match the survey-list calls in `phase0/entry16/both_ways.tsv` exactly, call and basis.
Entry 16 derived those by a shortcut from the calls tables -- a route lineage in CGIF01 changes category, and
in PROTOCOL.md 4.1's order that changes one step only. This rebuilds them the long way, from the per-run
levels, so the shortcut and the survey's caller are checked against each other. Needs only the committed
tables, so it can run at any time, also while a job runs.

**The numbers** (`--part numbers`). The per-run counts and levels the survey produced for three Phase 0 runs
(one shotgun, one RNA and the HiFi run) must equal Phase 0's committed ones, row for row. The survey's
per-run runner writes that table; give it with `--levels`. Without `--levels` this part is reported as not
run, because nothing has produced the numbers yet.

Writes `survey/stage1b_calls.tsv` (every rebuilt call beside entry 16's) and `survey/STAGE1B.md`. Exits
non-zero on any mismatch.

Usage:
  python scripts/run_stage1b.py
  python scripts/run_stage1b.py --part numbers --levels ~/phase1-data/survey_levels.tsv
"""
import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import survey_caller as S  # noqa: E402

__version__ = "0.1"

# (test, part) -> (levels table, how its rows are picked, the runs table, the calls table)
PARTS = [
    ("T1", "all runs", "t1/levels_entry10.tsv", None, "t1/runs.tsv", "t1/calls_entry10.tsv"),
    ("T2", "kept_in", "t2/levels.tsv", ("arm", "kept_in"), "t2/runs.tsv", "t2/calls.tsv"),
    ("T2", "held_out", "t2/levels.tsv", ("arm", "held_out"), "t2/runs.tsv", "t2/calls.tsv"),
    ("T3", "ottawa", "t3/levels.tsv", ("set", "ottawa"), "t3/runs.tsv", "t3/calls.tsv"),
    ("T3", "hyphosphere", "t3/levels.tsv", ("set", "hyphosphere"), "t3/runs.tsv", "t3/calls.tsv"),
    ("T3", "added_bacterium", "t3/levels.tsv", ("set", "added_bacterium"), "t3/runs.tsv", "t3/calls.tsv"),
    ("T4", "T1 full", "t4/levels.tsv", ("test+arm", "T1 full"), "t1/runs.tsv", "t4/calls.tsv"),
    ("T4", "T2 kept_in", "t4/levels.tsv", ("test+arm", "T2 kept_in"), "t2/runs.tsv", "t4/calls.tsv"),
    ("T4", "T2 held_out", "t4/levels.tsv", ("test+arm", "T2 held_out"), "t2/runs.tsv", "t4/calls.tsv"),
    ("T5", "all runs", "t5/levels.tsv", None, "t5/runs.tsv", "t5/calls.tsv"),
]
OUT_COLS = ["test", "part", "unit", "lineage", "source", "category", "call", "basis",
            "entry16_category", "entry16_call", "entry16_basis", "e5_lab_changed", "agrees"]


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_atomic(path, text):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(text)
    tmp.replace(path)


def pick(rows, how, runs):
    """The rows of one part of a test. T3's levels table has no set column, so the set comes from its runs
    table, by run; T4's levels table carries the test and the arm itself."""
    if how is None:
        return rows
    key, want = how
    if key == "test+arm":
        return [r for r in rows if f"{r['test']} {r['arm']}" == want]
    if key == "set":
        of = {r["run"]: r.get("set", "") for r in runs}
        return [r for r in rows if of.get(r["run"], "") == want]
    return [r for r in rows if r.get(key) == want]


def records_of(levels, runs):
    """Phase 0's per-run records for the caller, from a committed levels table. The fraction is worked out
    again from n and reads, because the table rounds it and E5 compares fractions."""
    by_run = {r["run"]: r for r in runs}
    out = []
    for x in levels:
        r = by_run.get(x["run"])
        if r is None:
            raise SystemExit(f"stage 1b: {x['run']} is in the levels table but not in the runs table")
        reads, n = float(x["reads"]), float(x["n"])   # T4's Logan arm scales both, so not always whole
        out.append({"run": x["run"], "unit": x["unit"], "kind": x["kind"], "prep": x["prep"],
                    "bioproject": x["bioproject"], "year": r["year"], "lab": r["lab"], "isolate": r["isolate"],
                    "lineage": x["lineage"], "source": x["source"], "n": n, "reads": reads,
                    "fungal": float(x["fungal_reads"]) if x["fungal_reads"] else 0.0,
                    "fraction": n / reads if reads else 0.0,
                    "level": x["level"], "informative": x["informative"] == "yes"})
    return out


def rebuild(test, part, recs, members, order):
    """Every call of one part, with the survey's caller and with Phase 0's whole E5."""
    units = []
    for x in recs:
        if x["unit"] not in units:
            units.append(x["unit"])
    isolate_of = {}
    for x in recs:                                        # the unit's isolate, from its first run, as Phase 0 takes it
        isolate_of.setdefault(x["unit"], x["isolate"])
    by_lineage = defaultdict(list)
    for x in recs:
        by_lineage[(x["lineage"], x["source"])].append(x)
    out = []
    for lineage, source in sorted(by_lineage, key=lambda k: order.get(k, (9, k[0]))):
        mine_all = by_lineage[(lineage, source)]
        category = S.category_of(lineage, source, members.get((lineage, source), ""))
        for unit in units:
            mine = [x for x in mine_all if x["unit"] == unit]
            if not mine:
                continue
            survey, phase0 = S.call_unit(mine, mine_all, category, isolate_of[unit])
            if not survey["signal"]:
                continue                                  # entry 16 lists the calls with signal
            out.append({"test": test, "part": part, "unit": unit, "lineage": lineage, "source": source,
                        "category": category, "call": survey["call"], "basis": survey["basis"],
                        "e5_lab_changed": "yes" if S.e5_changed(survey, phase0) else "no"})
    return out


def check_calls(phase0, out):
    """The survey's calls against entry 16's survey-list calls."""
    want = {(x["test"], x["part"], x["unit"], x["lineage"], x["source"]): x
            for x in read_tsv(phase0 / "entry16" / "both_ways.tsv")}
    rows, problems = [], []
    for test, part, lev, how, run_tab, call_tab in PARTS:
        if not (phase0 / lev).exists():
            problems.append(f"{test} {part}: {lev} is not there, so that test has not run")
            continue
        runs = read_tsv(phase0 / run_tab)
        levels = pick(read_tsv(phase0 / lev), how, runs)
        if not levels:
            problems.append(f"{test} {part}: no rows in {lev}")
            continue
        calls = read_tsv(phase0 / call_tab)
        members = {(c["lineage"], c["source"]): c["members"] for c in calls}
        order = {(c["lineage"], c["source"]): (i, "") for i, c in enumerate(calls)}
        recs = records_of(levels, runs)
        for got in rebuild(test, part, recs, members, order):
            key = (got["test"], got["part"], got["unit"], got["lineage"], got["source"])
            w = want.pop(key, None)
            if w is None:
                got.update({"entry16_category": "", "entry16_call": "", "entry16_basis": "", "agrees": "no"})
                problems.append(f"{' / '.join(key)}: a call with signal that entry 16 does not list")
            else:
                got.update({"entry16_category": w["category_survey"], "entry16_call": w["call_survey"],
                            "entry16_basis": w["basis_survey"]})
                same = (got["category"], got["call"], got["basis"]) == (w["category_survey"], w["call_survey"],
                                                                        w["basis_survey"])
                got["agrees"] = "yes" if same else "no"
                if not same:
                    problems.append(f"{' / '.join(key)}: {got['category']} / {got['call']} / {got['basis']}"
                                    f"  <>  {w['category_survey']} / {w['call_survey']} / {w['basis_survey']}")
            rows.append(got)
    for key in sorted(want):
        problems.append(f"{' / '.join(key)}: entry 16 lists this call, the rebuild does not make it")
    write_atomic(out / "stage1b_calls.tsv", "\t".join(OUT_COLS) + "\n"
                 + "".join("\t".join(str(r.get(c, "")) for c in OUT_COLS) + "\n" for r in rows))
    changed = [r for r in rows if r["e5_lab_changed"] == "yes"]
    return rows, changed, problems


def has_count(row):
    """Whether a levels row records a count at all."""
    return row is not None and (row.get("n") or "0").strip() not in ("", "0")


def check_numbers(phase0, levels_path, runs):
    """The survey's per-run counts and levels against Phase 0's committed ones.

    Only lineages where one side or the other records a count are compared. `build` writes a row for
    every lineage and every run with a route, n = 0 included, and the lineage set is the union over the
    runs it was given: Phase 0's T1 contributes 403 route lineages to SRR1659836 of which 15 have a
    count, because the other 388 came from its other runs. Stage 1b runs on three runs, so the union is
    smaller by construction, and comparing the unions compares the run sets rather than the method. A
    lineage with a count on either side is still compared, and so is one both tables carry whatever its
    count, so a count the survey loses, invents or gets wrong is caught. Only a lineage missing from one
    table and uncounted in the other is passed over, and the number passed over is reported.

    The per-run totals are compared separately, since they do not depend on the lineage set at all.
    """
    want = {}
    for lev in ("t1/levels_entry10.tsv", "t3/levels.tsv"):
        if (phase0 / lev).exists():
            for x in read_tsv(phase0 / lev):
                if x["run"] in runs:
                    want[(x["run"], x["lineage"], x["source"])] = x
    if not want:
        return [], [f"none of {', '.join(runs)} is in Phase 0's committed levels tables"], 0
    got = {(x["run"], x["lineage"], x["source"]): x for x in read_tsv(levels_path) if x["run"] in runs}
    problems = []

    for run in sorted(runs):
        a = next((v for k, v in want.items() if k[0] == run), None)
        b = next((v for k, v in got.items() if k[0] == run), None)
        if a is None or b is None:
            continue
        for col in ("reads", "fungal_reads"):
            if a[col] != b.get(col):
                problems.append(f"{run}: {col} is {b.get(col)}, Phase 0 has {a[col]}")

    compared, skipped = [], 0
    for key in sorted(set(want) | set(got)):
        a, b = want.get(key), got.get(key)
        # Only a row that one side does not have at all can be a smaller run set: where both tables
        # carry the lineage, the other columns are still compared, zero count or not.
        if (a is None or b is None) and not has_count(a) and not has_count(b):
            skipped += 1
            continue
        compared.append(key)
        if a is None:
            problems.append(f"{' / '.join(key)}: the survey has a count for this lineage, Phase 0 does not")
        elif b is None:
            problems.append(f"{' / '.join(key)}: Phase 0 has a count for this lineage, the survey does not")
        else:
            for col in ("n", "level", "informative", "reads", "fungal_reads", "cross_talk"):
                if a[col] != b.get(col):
                    problems.append(f"{' / '.join(key)}: {col} is {b.get(col)}, Phase 0 has {a[col]}")
    return compared, problems, skipped


def report(args, calls, changed, call_problems, number_rows, number_problems, skipped=0):
    n = len(calls)
    lines = [f"# Stage 1b: the same numbers as Phase 0 (`run_stage1b.py` v{__version__})", "",
             "PROTOCOL.md section 7. The survey must run Phase 0's method and nothing else.", ""]
    lines += ["## The calls", ""]
    if args.part == "numbers":
        lines += ["Not run in this pass (`--part numbers`).", ""]
    elif call_problems:
        lines += [f"**{len(call_problems)} problems**, over {n} calls with signal:", ""]
        lines += [f"- {p}" for p in call_problems[:40]]
        lines += ([f"- ... and {len(call_problems) - 40} more"] if len(call_problems) > 40 else []) + [""]
    else:
        lines += [f"Every one of the {n} calls with signal matches entry 16's survey-list call, category, "
                  "call and basis. Rebuilt from the per-run levels with the survey's caller "
                  "(`survey_caller.py`), so entry 16's shortcut and the survey's caller agree.", ""]
    if args.part != "numbers":
        lines += ["### E5's lab part, dropped for the known clades (4.3)", ""]
        if changed:
            lines += [f"It changes **{len(changed)}** of Phase 0's calls:", ""]
            lines += [f"- {r['test']} / {r['part']} / {r['unit']} / {r['lineage']}: {r['call']}" for r in changed]
            lines += ["", "PROTOCOL.md 4.3 says it changes nothing in Phase 0. Either the protocol or the "
                      "code is wrong; do not lock until this is settled.", ""]
        else:
            lines += ["It changes none of them, as PROTOCOL.md 4.3 says: no known-clade call in T1 to T5 is "
                      "\"contaminant\", so E5's lab part never decided one. T3's lab kit spike "
                      "(*Ralstonia*, a kit genus) keeps the whole of E5.", "",
                      "What that means, and it is worth being plain about it: this check gives **no "
                      "evidence either way** about the E5 change. E5's lab part decided no call in T1 to "
                      "T5 in any category, so keeping it, dropping it for the known clades, or dropping it "
                      "for everything all reproduce entry 16's calls exactly. The change is tested on "
                      "made-up records instead, in `tests/check_stage1b.py` part 1.", ""]
    lines += ["## The numbers", ""]
    if args.part == "calls":
        lines += ["Not run in this pass (`--part calls`).", ""]
    elif args.levels is None:
        lines += ["**Not run.** The survey's per-run runner has not been written, so nothing has produced "
                  "the numbers to compare. Give its levels table with `--levels` once it has.", ""]
    elif number_problems:
        lines += [f"**{len(number_problems)} problems**, over {len(number_rows)} lineages compared, of "
                  f"{', '.join(args.runs)}:", ""]
        lines += [f"- {p}" for p in number_problems[:40]]
        lines += ([f"- ... and {len(number_problems) - 40} more"] if len(number_problems) > 40 else []) + [""]
    else:
        lines += [f"Every one of the {len(number_rows)} lineages compared, of {', '.join(args.runs)}, has "
                  "Phase 0's counts and levels: n, level, informative, reads, fungal reads and cross-talk. "
                  "The per-run totals match too. Compared means every lineage either table carries for "
                  "these runs, zero rows included, apart from those passed over below.", ""]
    if args.part != "calls" and args.levels is not None and skipped:
        lines += [f"{skipped} lineages were passed over, having no count on either side. `build` writes a "
                  "row for every lineage and every run with a route, and the lineage set is the union over "
                  "the runs it was given, so Phase 0's table carries the route lineages of its other T1 "
                  "runs as zero rows for these three. Comparing those would compare the run sets, not the "
                  "method. A lineage with a count on either side is compared.", ""]
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--phase0", type=Path, default=ROOT / "phase0", help="the Phase 0 checkout")
    ap.add_argument("--out", type=Path, default=ROOT / "survey", help="where the table and the report go")
    ap.add_argument("--part", choices=["calls", "numbers", "both"], default="calls")
    ap.add_argument("--levels", type=Path, default=None, help="the survey's per-run levels table")
    ap.add_argument("--runs", nargs="+", default=["SRR36098601", "SRR1659836", "SRR36031820"],
                    help="the three runs of the numbers check: a shotgun DNA run, an RNA run and the HiFi run "
                         "(T1's only one). T1 has no total-RNA run, so the RNA one is poly-A")
    a = ap.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)

    calls, changed, call_problems = [], [], []
    if a.part in ("calls", "both"):
        calls, changed, call_problems = check_calls(a.phase0, a.out)
    number_rows, number_problems, skipped = [], [], 0
    if a.part in ("numbers", "both") and a.levels is not None:
        number_rows, number_problems, skipped = check_numbers(a.phase0, a.levels, set(a.runs))

    text = report(a, calls, changed, call_problems, number_rows, number_problems, skipped)
    write_atomic(a.out / "STAGE1B.md", text)
    print(text)
    bad = call_problems + number_problems + (["E5's lab part changes a Phase 0 call"] if changed else [])
    if bad:
        raise SystemExit(f"stage 1b: {len(bad)} problems; see {a.out / 'STAGE1B.md'}")
    print(f"stage 1b: {len(calls)} calls checked" + (f", {len(number_rows)} lineages" if number_rows else ""))


if __name__ == "__main__":
    main()
