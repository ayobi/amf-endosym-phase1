#!/usr/bin/env python3
"""Write the survey's runs as a table Phase 0's own code reads (`survey/phase0_runs.tsv`).

The survey runs Phase 0's method, so it runs Phase 0's code, and Phase 0's code starts from a runs table of
its own shape (`run_t1.read_runs`, RUN_COLS). Everything that table needs is already settled and committed
in `survey/units.tsv` (PROTOCOL.md 2.2): the unit, the isolate and lab for E5, the year for E1, the RNA
prep, the layout and the route. This script only joins and renames; it decides nothing.

Two columns do not come from there.

- `scored` is "yes" for every survey run. Phase 0 used it to mark the runs it reported but did not score;
  the survey scores every unit it calls, and `read_runs` requires the runs of a unit to agree.
- `reuse` is "" for every survey run, which is not the same as the survey's own reuse. Phase 0's `reuse`
  means its stage 0a outputs; the survey's means Phase 0's per-run outputs (PROTOCOL.md 2.5), which is a
  different thing and is the runner's to handle, not this table's. The survey's value is carried in `note`
  so it is visible and nothing is lost.

  python3 scripts/make_phase0_runs.py [--survey survey] [--out survey/phase0_runs.tsv]
"""
import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "phase0" / "scripts"))

__version__ = "0.1"

# Phase 0's RUN_COLS, in its order. Taken from run_t1 when it can be imported, so the two cannot drift.
FALLBACK_COLS = ["run", "unit", "control_id", "scored", "kind", "platform", "prep", "layout", "bioproject",
                 "year", "lab", "isolate", "route", "reuse", "note"]
FROM_UNITS = ("run", "unit", "kind", "platform", "prep", "layout", "bioproject", "year", "lab", "isolate",
              "route")
NOTES = {"full": "Phase 0 processed this run under entry 10; its outputs are reused (2.5)",
         "mapping": "JGI metatranscriptome; Phase 0 only mapped it, so the survey processes it in full (2.5)",
         "": ""}


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def run_cols():
    try:
        import run_t1
        return list(run_t1.RUN_COLS)
    except Exception:                                 # noqa: BLE001 - usable without the Phase 0 checkout
        return list(FALLBACK_COLS)


def build(survey):
    units = read_tsv(survey / "units.tsv")
    runs = {r["run"]: r for r in read_tsv(survey / "runs.tsv") if r.get("in_survey") == "yes"}
    missing = [u["run"] for u in units if u["run"] not in runs]
    extra = [k for k in runs if k not in {u["run"] for u in units}]
    if missing or extra:
        raise SystemExit(f"units.tsv and runs.tsv disagree: {len(missing)} only in units "
                         f"({missing[:3]}), {len(extra)} only in runs ({extra[:3]})")
    out = []
    for u in sorted(units, key=lambda x: int(x["order"])):
        reuse = runs[u["run"]].get("reuse", "")
        if reuse not in NOTES:
            raise SystemExit(f"{u['run']}: reuse is {reuse!r}, which 2.5 does not define")
        row = {c: "" for c in run_cols()}
        row.update({c: u[c] for c in FROM_UNITS})
        row["scored"] = "yes"
        row["note"] = NOTES[reuse]
        out.append(row)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--survey", type=Path, default=ROOT / "survey")
    ap.add_argument("--out", type=Path, default=ROOT / "survey" / "phase0_runs.tsv")
    a = ap.parse_args(argv)

    rows = build(a.survey)
    cols = run_cols()
    tmp = a.out.with_suffix(a.out.suffix + ".part")
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(a.out)

    # Phase 0's own reader is the test: if it accepts the table, the survey can be run through its code.
    try:
        import run_t1
        checked = run_t1.read_runs(a.out)
        print(f"{len(checked)} runs; Phase 0's read_runs accepts the table")
    except ImportError:
        print(f"{len(rows)} runs written; Phase 0's checkout is not here, so the table is unchecked")
    except ValueError as e:
        raise SystemExit(f"Phase 0's read_runs refuses the table:\n{e}")
    print(f"-> {a.out}")
    return rows


if __name__ == "__main__":
    main()
