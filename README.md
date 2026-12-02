# Phase 1: a survey of bacterial endosymbionts in public AMF sequencing data

Which public AMF isolates and lines carry bacterial endosymbionts, and which bacterial signals are only contaminants? Phase 0 ([ayobi/amf-endosym-phase0](https://github.com/ayobi/amf-endosym-phase0)) tested the caller on known cases. This repository holds the survey that runs it on the public data.

**Status:** protocol draft v0.3 (`PROTOCOL.md`), not locked. No survey reads have been fetched.

| Path | What it holds |
|---|---|
| `PROTOCOL.md` | The survey's protocol (draft) |
| `phase0/` | Phase 0's repository, a git submodule pinned at commit 0d6a641: its scripts, inventory, references list and environments, used unchanged |
| `scripts/make_survey_runs.py` | Sorts the 4,907 runs of Phase 0's inventory into the groups of `PROTOCOL.md` 2.1, and writes `survey/runs.tsv` and `survey/RUNS.md` |
| `survey/runs.tsv` | Every run: its group, whether it is in the survey and why, the Phase 0 outputs it reuses, what to fetch, and its place in the order of `PROTOCOL.md` section 6 |
| `survey/RUNS.md` | The counts: groups, reuse, what to fetch, and the order of the RNA BioProjects |
| `tests/check_survey_runs.py` | Checks `make_survey_runs.py`, and that Phase 0's inventory gives the numbers in `PROTOCOL.md` 2.1. Needs only Python |

## Getting it

```
git clone --recurse-submodules https://github.com/ayobi/amf-endosym-phase1
cd amf-endosym-phase1
python tests/check_survey_runs.py
python scripts/make_survey_runs.py    # makes survey/ again; git shows no change
```
