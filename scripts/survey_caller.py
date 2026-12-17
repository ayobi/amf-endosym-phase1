"""The survey's caller (PROTOCOL.md 4.3): Phase 0's `call_lineages.call()`, with the survey's list of known
endosymbiont clades and the survey's one change to E5.

Two differences from Phase 0, and nothing else:

1. *The list of known clades.* `SURVEY_CLADE_GENERA` (entry 16), which adds CGIF01, GTDB's name for the MRE
   group, as CaMg/MRE. It changes the category of a route lineage, never a mapped one.
2. *E5's lab part does not apply to a known clade* (section 14, choice 4). Under Phase 0's rule a lineage
   present at a similar level in two or more unrelated isolates of the same lab fails E5 and is called
   contaminant, before the known-clade step. That part is there to catch kit and lab contamination, but MRE
   are expected across Glomeromycota and CaGg across Gigasporaceae, so a lab culturing several carrying
   isolates would have a known clade called contaminant for being common. A known clade is therefore called
   with an empty lab background. Kit genera, other known genera and novel lineages keep the whole of E5.
   E5's organelle and cross-talk parts are not here at all: they are applied when levels are made.

Phase 0's own files are not touched: this is the survey's code, calling `call_lineages.call()` unchanged.

Every call is also made Phase 0's way, with the whole of E5, so the report can give both side by side, as
entry 16 did for its two lists. On Phase 0's own data the two must agree, because no known-clade call in
T1 to T5 is "contaminant"; `scripts/run_stage1b.py` is what checks that.
"""
import sys
from collections import defaultdict
from pathlib import Path

PHASE0 = Path(__file__).resolve().parent.parent / "phase0" / "scripts"
if str(PHASE0) not in sys.path:
    sys.path.insert(0, str(PHASE0))
import call_lineages as C  # noqa: E402

__version__ = "0.1"

KNOWN = "known endosymbiont clade"


def category_of(lineage, source, members):
    """E6's category for a lineage, with the survey's list of known clades (entry 16). members: the genus
    names a route lineage was joined from, as the calls tables write them, or empty for a novel one."""
    if source == "mapped":
        return C.category_of_mapped(lineage)
    genera = [x.strip() for x in members.split(",") if x.strip()] if isinstance(members, str) else list(members)
    return C.category_of_route(genera or None, C.SURVEY_CLADE_GENERA)


def background_of(records, unit_records, isolate_of):
    """The lab background for one unit and lineage, as Phase 0 builds it (run_t1.py): the read fractions of
    the lineage in present runs of other named isolates from the labs where this unit has a present run.
    records: every run of the lineage, over the survey or the part being called; unit_records: this unit's;
    isolate_of: the unit's own isolate."""
    labs = {x["lab"] for x in unit_records if x["level"] == "present"}
    out = defaultdict(list)
    for y in records:
        if y["lab"] in labs and y["isolate"] not in (isolate_of, "none") and y["level"] == "present":
            out[y["isolate"]].append(float(y["fraction"]))
    return dict(out)


def call_unit(unit_records, records, category, isolate_of):
    """The survey's call and Phase 0's, for one unit and lineage: (survey, phase0). They differ only where
    E5's lab part would have changed a known clade's call."""
    background = background_of(records, unit_records, isolate_of)
    phase0 = C.call(unit_records, category, background)
    survey = C.call(unit_records, category, {}) if category == KNOWN else phase0
    return survey, phase0


def e5_changed(survey, phase0):
    """Whether dropping E5's lab part changed this call."""
    return (survey["call"], survey["basis"]) != (phase0["call"], phase0["basis"])
