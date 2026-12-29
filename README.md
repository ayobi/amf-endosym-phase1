# Phase 1: a survey of bacterial endosymbionts in public AMF sequencing data

Which public AMF isolates and lines carry bacterial endosymbionts, and which bacterial signals are only contaminants? Phase 0 ([ayobi/amf-endosym-phase0](https://github.com/ayobi/amf-endosym-phase0)) tested the caller on known cases. This repository holds the survey that runs it on the public data.

**Status:** protocol draft v0.6 (`PROTOCOL.md`), not locked. No survey reads have been fetched. Stage 1c (the units) is done. The host check is written and tested; stage 1a runs it on Phase 0's runs, and stage 1b (the same numbers as Phase 0) follows.

| Path | What it holds |
|---|---|
| `PROTOCOL.md` | The survey's protocol (draft) |
| `phase0/` | Phase 0's repository, a git submodule pinned at commit 0d6a641: its scripts, inventory, references list and environments, used unchanged |
| `scripts/make_survey_runs.py` | Sorts the 4,907 runs of Phase 0's inventory into the groups of `PROTOCOL.md` 2.1, and writes `survey/runs.tsv` and `survey/RUNS.md` |
| `survey/runs.tsv` | Every run: its group, whether it is in the survey and why, the Phase 0 outputs it reuses, what to fetch, and its place in the order of `PROTOCOL.md` section 6 (704 of the 4,907 are in the survey) |
| `survey/RUNS.md` | The counts: groups, reuse, what to fetch, and the order of the RNA BioProjects |
| `scripts/make_units.py` | Gives each survey run its unit, isolate, line, lab, year and RNA prep (`PROTOCOL.md` 2.2), and writes `survey/units.tsv` and `survey/UNITS.md` |
| `survey/labs.tsv`, `survey/synonyms.tsv`, `survey/overrides.tsv` | The hand-made tables behind the units: SRA center names to labs, isolate names that are one isolate, and corrections by project, BioSample or run, each with its source or reason |
| `survey/lines.tsv`, `survey/isolates.tsv`, `survey/regroup.tsv` | The hand-made tables from stage 1c: names that are a line of another isolate, isolates confirmed as one culture shared between labs, and runs whose SRA labels do not say what the run holds |
| `survey/DECISIONS.md` | Stage 1c: every item on the units list, what was decided, the source, and what it changes |
| `scripts/host_check.py` | The host identity check of `PROTOCOL.md` section 5: places a run's eukaryotic SSU pieces against SILVA and says pass, fail or unchecked |
| `scripts/run_stage1a.py` | Stage 1a end to end: fetch each run, cut its SSU pieces, delete its reads, run the host check, score it |
| `survey/expected_hosts.tsv` | The 133 runs stage 1a scores the check on, each with what is expected of it and why |
| `survey/units.tsv` | Every survey run's unit, isolate, line, lab, year and RNA prep, with where each came from and what is still to check |
| `survey/UNITS.md` | The units, the labs, isolates seen in more than one lab, and what stage 1c settled |
| `scripts/keep_going.sh` | Runs stage 1a until it finishes, starting it again if it stops, detached from any terminal. The way to start a long pass |
| `scripts/progress.sh` | Where a stage 1a pass has got to: running or not, rows written, errors, pace and finish time, free disk. Reads only the log and the rows |
| `scripts/survey_caller.py` | The survey's caller (`PROTOCOL.md` 4.3): Phase 0's `call_lineages.call()` with the survey's list of known clades, and E5's lab part dropped for a known clade |
| `scripts/run_stage1b.py` | Stage 1b: the survey's calls against `entry16/both_ways.tsv`, and its per-run counts and levels against Phase 0's committed tables |
| `survey/stage1b_calls.tsv`, `survey/STAGE1B.md` | Stage 1b: every rebuilt call beside entry 16's, and what the check found |
| `tests/check_survey_runs.py` | Checks `make_survey_runs.py`, and that Phase 0's inventory gives the numbers in `PROTOCOL.md` 2.1. Needs only Python |
| `tests/check_units.py` | Checks `make_units.py`, and that Phase 0's runs keep their units and labs. Needs only Python |
| `tests/check_host_check.py` | Checks `host_check.py` at every edge of the rule, the committed expected list against Phase 0, and `run_stage1a.py`'s read handling. Needs only Python |
| `tests/check_stage1b.py` | Checks the survey's caller on made-up records where E5's lab part fires, the numbers half of stage 1b, and the calls half for real. Needs only Python |

## Getting it

```
git clone --recurse-submodules https://github.com/ayobi/amf-endosym-phase1
cd amf-endosym-phase1
python tests/check_survey_runs.py
python tests/check_units.py
python tests/check_host_check.py
python tests/check_stage1b.py
python scripts/make_survey_runs.py    # these two make survey/ again; git shows no change
python scripts/make_units.py
python scripts/run_stage1b.py         # the calls half; needs only the committed tables
```
