# Stage 1b: the same numbers as Phase 0 (`run_stage1b.py` v0.1)

PROTOCOL.md section 7. The survey must run Phase 0's method and nothing else.

## The calls

Every one of the 679 calls with signal matches entry 16's survey-list call, category, call and basis. Rebuilt from the per-run levels with the survey's caller (`survey_caller.py`), so entry 16's shortcut and the survey's caller agree.

### E5's lab part, dropped for the known clades (4.3)

It changes none of them, as PROTOCOL.md 4.3 says: no known-clade call in T1 to T5 is "contaminant", so E5's lab part never decided one. T3's lab kit spike (*Ralstonia*, a kit genus) keeps the whole of E5.

What that means, and it is worth being plain about it: this check gives **no evidence either way** about the E5 change. E5's lab part decided no call in T1 to T5 in any category, so keeping it, dropping it for the known clades, or dropping it for everything all reproduce entry 16's calls exactly. The change is tested on made-up records instead, in `tests/check_stage1b.py` part 1.

## The numbers

Not run in this pass (`--part calls`).

