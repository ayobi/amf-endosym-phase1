#!/usr/bin/env python3
"""Checks for the survey's caller and stage 1b (PROTOCOL.md 4.3 and section 7).

Part 1 is the one that matters. Stage 1b, run on Phase 0's data, **cannot** see the survey's change to E5:
E5's lab part never decided a call in T1 to T5, for any category, so dropping it for the known clades, or
for everything, or keeping it, all give entry 16's calls. (Mutating `survey_caller.py` either way leaves
`run_stage1b.py` passing; that is a fact about Phase 0's data, not a hole in the check.) So the change is
tested here instead, on made-up records where E5's lab part does fire.

Part 2 checks the numbers half of stage 1b catches a changed count, a changed level and a missing lineage.
Part 3 runs the calls half for real, against the committed tables, and expects it to pass.

Usage:
  python tests/check_stage1b.py
"""
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import run_stage1b as B  # noqa: E402
import survey_caller as S  # noqa: E402

PASS = []


def ok(what):
    PASS.append(what)
    print(f"  ok  {what}")


def run(unit, lineage, level, fraction, isolate, lab, bioproject="P1", year="2020", kind="DNA", n=1000,
        reads=1_000_000, fungal=500_000, informative=True):
    return {"run": f"{unit}-{lineage}-{level}", "unit": unit, "kind": kind, "prep": "dna", "lab": lab,
            "isolate": isolate, "bioproject": bioproject, "year": year, "lineage": lineage, "source": "route",
            "n": n, "reads": reads, "fungal": fungal, "fraction": fraction, "level": level,
            "informative": informative}


def part1():
    """E5's lab part: dropped for a known clade, kept for everything else."""
    print("part 1: E5's lab part and the known clades")

    # One lab, three isolates, the lineage present at a similar level in all three: E5's lab part fires.
    mine = [run("A", "CaMg/MRE", "present", 0.01, "A", "ottawa")]
    others = [run("B", "CaMg/MRE", "present", 0.01, "B", "ottawa"),
              run("C", "CaMg/MRE", "present", 0.01, "C", "ottawa")]
    recs = mine + others

    bg = S.background_of(recs, mine, "A")
    assert sorted(bg) == ["B", "C"], bg
    ok("the lab background holds the other two isolates of the lab")

    survey, phase0 = S.call_unit(mine, recs, S.KNOWN, "A")
    assert phase0["call"] == "contaminant" and "E5 fails" in phase0["basis"], phase0
    ok("Phase 0's whole E5 calls a known clade in 3 isolates of one lab a contaminant")
    assert survey["call"] != "contaminant", survey
    assert survey["e5"] is True and survey["e5_isolates"] == [], survey
    ok(f"the survey does not: {survey['call']} ({survey['basis']})")
    assert S.e5_changed(survey, phase0)
    ok("e5_changed says so")

    # The same records as a kit genus: E5's lab part still applies.
    survey, phase0 = S.call_unit(mine, recs, "kit-contaminant genus", "A")
    assert survey["call"] == phase0["call"] == "contaminant", (survey, phase0)
    assert "E5 fails" in survey["basis"], survey
    ok("a kit genus in the same place keeps the whole of E5")
    assert not S.e5_changed(survey, phase0)

    # And as a novel lineage, and as another known genus.
    for category in ("novel", "other known genus"):
        survey, phase0 = S.call_unit(mine, recs, category, "A")
        assert survey["call"] == phase0["call"] == "contaminant", (category, survey)
    ok("a novel lineage and another known genus keep it too")

    # Two isolates are the threshold: one carrying neighbour leaves E5 passing for everyone.
    recs2 = mine + others[:1]
    for category in (S.KNOWN, "kit-contaminant genus", "novel"):
        survey, phase0 = S.call_unit(mine, recs2, category, "A")
        assert survey["e5"] is True and phase0["e5"] is True, (category, survey, phase0)
        assert not S.e5_changed(survey, phase0)
    ok("one carrying neighbour is not enough for E5's lab part, in any category")

    # The unit's own isolate, and unnamed material, are never background (Phase 0's rule).
    same = mine + [run("A2", "CaMg/MRE", "present", 0.01, "A", "ottawa"),
                   run("N", "CaMg/MRE", "present", 0.01, "none", "ottawa")]
    assert S.background_of(same, mine, "A") == {}, S.background_of(same, mine, "A")
    ok("another run of the same isolate, and material with no isolate, are not background")

    # Another lab's isolates are not background either.
    far = mine + [run("B", "CaMg/MRE", "present", 0.01, "B", "tartu"),
                  run("C", "CaMg/MRE", "present", 0.01, "C", "tartu")]
    assert S.background_of(far, mine, "A") == {}
    ok("isolates of another lab are not background")

    # A neighbour more than tenfold lower does not count (E5 compares levels).
    low = mine + [run("B", "CaMg/MRE", "present", 0.0001, "B", "ottawa"),
                  run("C", "CaMg/MRE", "present", 0.0001, "C", "ottawa")]
    _, phase0 = S.call_unit(mine, low, "novel", "A")
    assert phase0["e5"] is True, phase0
    ok("a neighbour at a hundredth of the level does not fail E5")

    # The survey's list of clades: CGIF01 is a known clade, and only for a route lineage.
    assert S.category_of("CGIF01 (route)", "route", "CGIF01") == S.KNOWN
    assert S.category_of("Ralstonia", "mapped", "") == "kit-contaminant genus"
    ok("CGIF01 is a known clade by the survey's list; a mapped lineage keeps Phase 0's category")


def part2():
    """The numbers check: it catches a wrong count, and passes a table that is only a smaller run set."""
    print("part 2: the numbers check")
    phase0 = ROOT / "phase0"
    src = phase0 / "t1" / "levels_entry10.tsv"
    head = src.read_text().splitlines()
    cols = head[0].split("\t")
    want = [r for r in head[1:] if r.split("\t")[0] == "SRR36098601"]
    assert want, "SRR36098601 is not in t1/levels_entry10.tsv"
    ni = cols.index("n")
    counted = [r for r in want if r.split("\t")[ni].strip() not in ("", "0")]
    zeros = [r for r in want if r not in counted]
    assert counted and zeros, (len(counted), len(zeros))

    with tempfile.TemporaryDirectory() as d:
        good = Path(d) / "levels.tsv"
        good.write_text("\n".join([head[0]] + want) + "\n")
        rows, problems, skipped = B.check_numbers(phase0, good, {"SRR36098601"})
        assert not problems, problems[:3]
        assert len(rows) == len(want) and skipped == 0, (len(rows), len(want), skipped)
        ok(f"the identical table passes with all {len(rows)} lineages compared and none passed over")

        # The real case: the survey runs a subset, so `build` never makes the zero rows at all.
        sub = Path(d) / "subset.tsv"
        sub.write_text("\n".join([head[0]] + counted) + "\n")
        rows2, problems2, skipped2 = B.check_numbers(phase0, sub, {"SRR36098601"})
        assert not problems2, problems2[:3]
        assert skipped2 == len(zeros), (skipped2, len(zeros))
        ok(f"a table with only the counted lineages passes too, {skipped2} passed over")

        for col, change, what in (("n", lambda v: "0", "a changed count"),
                                  ("level", lambda v: "present", "a changed level"),
                                  ("informative", lambda v: "no" if v == "yes" else "yes",
                                   "a flipped informative")):
            i = cols.index(col)
            lines = []
            for r in want:
                f = r.split("\t")
                f[i] = change(f[i])
                lines.append("\t".join(f))
            bad = Path(d) / "bad.tsv"
            bad.write_text("\n".join([head[0]] + lines) + "\n")
            _, problems, _ = B.check_numbers(phase0, bad, {"SRR36098601"})
            assert problems, what
            ok(f"{what} is caught ({len(problems)} rows)")

        # A lineage with a count that the survey has lost, which no amount of zero rows can excuse.
        short = Path(d) / "short.tsv"
        short.write_text("\n".join([head[0]] + [r for r in want if r != counted[0]]) + "\n")
        _, problems, _ = B.check_numbers(phase0, short, {"SRR36098601"})
        assert len(problems) == 1 and "the survey does not" in problems[0], problems
        ok("a lineage Phase 0 counted and the survey lost is caught")

        # Losing a zero row is not a problem: that is what a smaller run set looks like.
        nozero = Path(d) / "nozero.tsv"
        nozero.write_text("\n".join([head[0]] + [r for r in want if r != zeros[0]]) + "\n")
        _, problems, _ = B.check_numbers(phase0, nozero, {"SRR36098601"})
        assert not problems, problems[:3]
        ok("a lineage Phase 0 has only as a zero row is not a problem")

        # A zero row both tables carry is still compared: only an absent one is excused.
        both = Path(d) / "bothzero.tsv"
        i = cols.index("level")
        lines = []
        for r in want:
            f = r.split("\t")
            if r in zeros:
                f[i] = "present"
            lines.append("\t".join(f))
        both.write_text("\n".join([head[0]] + lines) + "\n")
        _, problems, _ = B.check_numbers(phase0, both, {"SRR36098601"})
        assert problems and any("level is present" in p for p in problems), problems[:3]
        ok(f"a zero row both tables carry is still compared ({len(problems)} caught)")

        extra = Path(d) / "extra.tsv"
        f = counted[0].split("\t")
        f[cols.index("lineage")] = "Nocardia-not-in-phase0"
        extra.write_text("\n".join([head[0]] + want + ["\t".join(f)]) + "\n")
        _, problems, _ = B.check_numbers(phase0, extra, {"SRR36098601"})
        assert len(problems) == 1 and "Phase 0 does not" in problems[0], problems
        ok("a counted lineage Phase 0 does not have is caught")

        # The per-run totals are compared on their own, so they cannot hide behind the lineage set.
        tot = Path(d) / "totals.tsv"
        i = cols.index("reads")
        lines = []
        for r in want:
            f = r.split("\t")
            f[i] = str(int(f[i]) + 1)
            lines.append("\t".join(f))
        tot.write_text("\n".join([head[0]] + lines) + "\n")
        _, problems, _ = B.check_numbers(phase0, tot, {"SRR36098601"})
        assert any(p.startswith("SRR36098601: reads") for p in problems), problems[:3]
        ok("a changed per-run read total is caught on its own")


def part3():
    """The calls half, for real."""
    print("part 3: the calls against entry 16")
    with tempfile.TemporaryDirectory() as d:
        r = subprocess.run([sys.executable, str(ROOT / "scripts" / "run_stage1b.py"), "--out", d],
                           capture_output=True, text=True)
        assert r.returncode == 0, r.stdout + r.stderr
        assert "matches entry 16's survey-list call" in r.stdout, r.stdout
        n = sum(1 for _ in open(Path(d) / "stage1b_calls.tsv")) - 1
        assert n > 600, n
        ok(f"{n} calls rebuilt from the per-run levels, all matching entry 16")


if __name__ == "__main__":
    part1()
    part2()
    part3()
    print(f"\nPASS: {len(PASS)} checks")
