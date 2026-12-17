"""Check scripts/make_units.py v0.2 (PROTOCOL.md 2.2 and 2.3).

Part 1, synthetic runs. Phase 0's runs keep their unit, lab and prep, and their isolates map one to one;
survey runs join an open Phase 0 unit of the same isolate and line (by a synonym, the "A=B" form of an
organism name, a renamed species in the same genus, or the pair hint B+), but never a closed one; the same
name in two genera gives two isolates; a name that describes a sample means no isolate and a BioSample unit;
the strain part of an organism name is used when there is no isolate field; overrides set the isolate, line,
lab and prep, with {sample_prefix} and {biosample}; labs come from labs.tsv, GEO gives a placeholder and a
flag, other centers stand as they are; prep comes from LibrarySelection; years from Collection_Date. Flags:
an isolate in two labs, a name that is another plus one letter. A rerun gives the same files. Refusals: an
override of a Phase 0 run, an unknown override field, an override with no reason, a Phase 0 unit the script
does not know, a Phase 0 year the run tables contradict, a run missing from the run tables.

Part 2, the real tables (phase0/ and survey/, if present): every survey run has one unit; Phase 0's runs
keep their units and labs, and its isolates map one to one; SL1 takes PRJNA477348's DAOM 240409 runs; the
committed survey/units.tsv is what the script makes now.

Needs only Python.
"""
import contextlib
import csv
import io
import shutil
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

here = Path(__file__).resolve().parent
root = here.parent
sys.path.insert(0, str(root / "scripts"))
import make_units as U  # noqa: E402

fails = []


def check(cond, msg):
    if not cond:
        fails.append(msg)


INV_COLS = ["run", "bioproject", "biosample", "organism", "isolate_hint", "pair_hint", "role", "data_class"]
TAB_COLS = ["Run", "Organism", "BioSample", "Center Name", "Collection_Date", "LibrarySelection", "LibraryLayout",
            "Sample Name"]
P0_COLS = ["run", "unit", "kind", "platform", "prep", "layout", "bioproject", "year", "lab", "isolate", "route"]
RUN_COLS = ["order", "run", "group", "in_survey", "bioproject"]

# run, group, bioproject, biosample, organism, isolate_hint, pair_hint, center, date, selection, sample name
RUNS = [
    ("SRR1", "shotgun DNA, short reads", "PRJNA1", "SAMN1", "Rhizophagus irregularis", "C2", "", "UNIVERSITY OF OTTAWA",
     "1999-01", "PCR", "s1"),
    ("SRR2", "RNA, short reads", "PRJNA2", "SAMN2", "Rhizophagus intraradices", "C2", "", "UNIVERSITY OF LAUSANNE",
     "2014", "PCR", "s2"),
    ("SRR3", "RNA, short reads", "PRJNA3", "SAMN3", "Rhizophagus irregularis DAOM 181602=DAOM 197198", "DAOM 181602",
     "", "NIBB", "not collected", "PolyA", "s3"),
    ("SRR4", "shotgun DNA, short reads", "PRJNA4", "SAMN4", "Rhizophagus irregularis", "DAOM-197198", "",
     "UNIVERSITY OF OTTAWA", "2020", "Restriction Digest", "s4"),
    ("SRR5", "RNA, short reads", "PRJNA5", "SAMN5", "Geosiphon pyriformis", "uo1", "", "UNIVERSITY OF OTTAWA", "2018",
     "PCR", "s5"),
    ("SRR6", "shotgun DNA, short reads", "PRJNA6", "SAMN6", "Paraglomus occultum", "Uo1", "", "UNIVERSITY OF OTTAWA",
     "2017", "PCR", "s6"),
    ("SRR7", "RNA, short reads", "PRJNA7", "SAMN7", "fungus metagenome", "", "", "JGI", "2015", "other", "s7"),
    ("SRR8", "RNA, short reads", "PRJNA8", "SAMN8", "Gigaspora margarita", "BEG34", "", "JGI", "", "other", "s8"),
    ("SRR9", "RNA, short reads", "PRJNA9", "SAMN9", "Gigaspora margarita", "BEG34", "B+;wild type", "CNR", "", "cDNA",
     "s9"),
    ("SRR10", "RNA, short reads", "PRJNA10", "SAMN10", "Rhizophagus irregularis", "soil fungi", "", "GEO", "2021",
     "Oligo-dT", "s10"),
    ("SRR11", "shotgun DNA, short reads", "PRJNA11", "SAMN11", "Glomus sp. acp3", "", "", "WELLCOME SANGER INSTITUTE",
     "", "RANDOM", "s11"),
    ("SRR12", "shotgun DNA, short reads", "PRJNA12", "SAMN12", "Rhizophagus cf. irregularis MUCL 46240", "", "",
     "UDEM", "", "RANDOM", "s12"),
    ("SRR13", "RNA, short reads", "PRJNA13", "SAMN13", "Rhizophagus irregularis", "", "", "UNIVERSITY OF LAUSANNE", "",
     "unspecified", "Sc2a_Con_rep1"),
    ("SRR14", "RNA, short reads", "PRJNA13", "SAMN14", "Rhizophagus irregularis", "", "", "UNIVERSITY OF LAUSANNE", "",
     "unspecified", "Sc2_GR_rep2"),
    ("SRR15", "RNA, short reads", "PRJNA15", "SAMN15", "Rhizophagus irregularis", "", "", "UNIVERSITY OF LAUSANNE", "",
     "Reduced Representation", "s15"),
    ("SRR16", "RNA, short reads", "PRJNA16", "SAMN16", "Rhizophagus irregularis", "Rhizophagus irregularis MUCL 43194",
     "", "SOMEWHERE", "2020", "Inverse rRNA", "s16"),
    ("SRR17", "HiFi", "PRJNA17", "SAMN17", "Rhizophagus irregularis", "A4", "", "UNIVERSITY OF OTTAWA", "2021",
     "RANDOM", "s17"),
    ("SRR18", "RNA, short reads", "PRJNA18", "SAMN18", "Rhizophagus irregularis", "isolate 09", "", "SDSU", "2017",
     "cDNA", "s18"),
    ("SRR19", "RNA, short reads", "PRJNA19", "SAMN19", "Rhizophagus irregularis", "C2", "", "UNIVERSITY OF OTTAWA", "",
     "RANDOM", "s19"),
    ("SRR20", "RNA, short reads", "PRJNA20", "SAMN20", "Gigaspora margarita", "BEG 34", "", "CNR", "", "cDNA", "s20"),
    ("SRR21", "RNA, short reads", "PRJNA21", "SAMN21", "Rhizophagus irregularis", "MUCL 43194", "", "UCLOUVAIN", "",
     "cDNA", "s21"),
]
# Phase 0's runs: run, test, unit, kind, platform, prep, year, lab, isolate
PHASE0 = [("SRR1", "t3", "R. irregularis C2", "DNA", "short", "dna", "1999", "Ottawa", "C2"),
          ("SRR4", "t3", "R. irregularis DAOM 197198", "DNA", "short", "dna", "2020", "Ottawa", "DAOM197198"),
          ("SRR8", "t1", "BEG34 JGI MT", "RNA", "short", "unstated", "", "JGI", "BEG34"),
          ("SRR17", "t3", "R. irregularis A4", "DNA", "hifi", "dna", "2021", "Ottawa", "A4")]
LABS = [("UNIVERSITY OF OTTAWA", "Ottawa", "x"), ("UNIVERSITY OF LAUSANNE", "Lausanne", "x"), ("NIBB", "NIBB", "x"),
        ("JGI", "JGI", "x"), ("CNR", "Torino", "x")]
SYNONYMS = [("Rhizophagus", "DAOM 240409", "SL1", "x")]
OVERRIDES = [("PRJNA13", "isolate", "{sample_prefix}", "sample names"),
             ("PRJNA15", "isolate", "Sc2", "a note"), ("PRJNA15", "line", "{biosample}", "lines not named"),
             ("PRJNA16", "lab", "Somewhere lab", "a paper"), ("SRR18", "prep", "total RNA", "the paper says so"),
             ("SRR21", "line", "hyphosphere set (T3)", "a closed unit's line, to see that it stays closed")]
LINES = [("Rhizophagus", "Sc2a", "Sc2", "a", "the project record calls it a single spore line of Sc2")]
ISOLATES = [("Rhizophagus", "C2", "one isolate, sent from Lausanne to Ottawa")]


def write(d, runs=RUNS, phase0=PHASE0, overrides=OVERRIDES, lines=LINES, isolates=ISOLATES, drop=()):
    p0, sv = d / "phase0", d / "survey"
    (p0 / "inventory").mkdir(parents=True)
    sv.mkdir()

    def tsv(path, cols, rows):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    tsv(p0 / "inventory" / "runs_tagged.tsv", INV_COLS,
        [{"run": r[0], "bioproject": r[2], "biosample": r[3], "organism": r[4], "isolate_hint": r[5],
          "pair_hint": r[6], "role": "screen", "data_class": "x"} for r in runs])
    rows = [{"Run": r[0], "Organism": r[4], "BioSample": r[3], "Center Name": r[7], "Collection_Date": r[8],
             "LibrarySelection": r[9], "LibraryLayout": "PAIRED", "Sample Name": r[10]} for r in runs if r[0] not in drop]
    for i, f in enumerate("ABC"):
        with open(p0 / "inventory" / f"SraRunTable_{f}.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=TAB_COLS)
            w.writeheader()
            w.writerows(rows[i::3])
    for t in U.PHASE0_TESTS:
        (p0 / t).mkdir()
        tsv(p0 / t / "runs.tsv", P0_COLS,
            [{"run": x[0], "unit": x[2], "kind": x[3], "platform": x[4], "prep": x[5], "layout": "PAIRED",
              "bioproject": "", "year": x[6], "lab": x[7], "isolate": x[8], "route": ""} for x in phase0 if x[1] == t])
    tsv(sv / "runs.tsv", RUN_COLS, [{"order": i, "run": r[0], "group": r[1], "in_survey": "yes", "bioproject": r[2]}
                                    for i, r in enumerate(runs, 1)])
    tsv(sv / "labs.tsv", ["center", "lab", "source"], [dict(zip(["center", "lab", "source"], x)) for x in LABS])
    tsv(sv / "synonyms.tsv", ["genus", "name", "same_as", "source"],
        [dict(zip(["genus", "name", "same_as", "source"], x)) for x in SYNONYMS])
    tsv(sv / "overrides.tsv", ["accession", "field", "value", "reason"],
        [dict(zip(["accession", "field", "value", "reason"], x)) for x in overrides])
    tsv(sv / "lines.tsv", ["genus", "name", "isolate", "line", "source"],
        [dict(zip(["genus", "name", "isolate", "line", "source"], x)) for x in lines])
    tsv(sv / "isolates.tsv", ["genus", "isolate", "source"],
        [dict(zip(["genus", "isolate", "source"], x)) for x in isolates])


def make(d):
    with contextlib.redirect_stdout(io.StringIO()):
        return U.main(["--phase0", str(d / "phase0"), "--survey", str(d / "survey")])


def refused(name, expect, **kw):
    t = Path(tempfile.mkdtemp())
    try:
        write(t, **kw)
        try:
            make(t)
            fails.append(f"refusal, {name}: the script went on")
        except ValueError as e:
            check(expect in str(e), f"refusal, {name}: message {e!r} does not say {expect!r}")
            check(not (t / "survey" / "units.tsv").exists(), f"refusal, {name}: something was written")
    finally:
        shutil.rmtree(t, ignore_errors=True)


# ===================================================================== part 1 ===

check(U.__version__ == "0.2", "make_units.py is v0.2")
check(U.key("DAOM-197198") == U.key("daom 197198") == "DAOM197198", "names match without spaces, hyphens or case")
check(U.strain_part("Glomus sp. acp3") == "acp3" and U.strain_part("Rhizophagus cf. irregularis MUCL 46240")
      == "MUCL 46240" and U.strain_part("Rhizophagus irregularis") == "" and U.strain_part("fungus metagenome") == "",
      "the strain part of an organism name")
check(U.clean_isolate("Rhizophagus irregularis MUCL 43194", "Rhizophagus irregularis") == ("MUCL 43194", []),
      "the organism's words come off an isolate name")
check(U.clean_isolate("DAOM 181602=DAOM 197198", "x") == ("DAOM 181602", ["DAOM 197198"]), "A=B names")
for s in ("soil fungi", "multiple set 4", "peptide treated", "fungus", "missing"):
    check(U.clean_isolate(s, "Rhizophagus irregularis")[0] == "", f"{s!r} names a sample, not a culture")

tmp = Path(tempfile.mkdtemp())
try:
    write(tmp)
    rows = make(tmp)
    by = {r["run"]: r for r in rows}
    check([r["run"] for r in rows] == [r[0] for r in RUNS], "one row per survey run, in order")
    # Phase 0's runs
    check(by["SRR1"]["unit"] == "R. irregularis C2" and by["SRR1"]["lab"] == "Ottawa" and by["SRR1"]["prep"] == "dna",
          "a Phase 0 run keeps its unit, lab and prep")
    check(by["SRR8"]["unit"] == "BEG34 JGI MT" and by["SRR8"]["prep"] == "unstated", "a closed Phase 0 unit")
    # joining
    check(by["SRR2"]["unit"] == "R. irregularis C2" and by["SRR2"]["isolate"] == "Rhizophagus C2",
          "R. intraradices C2 joins R. irregularis C2 (same genus)")
    check(by["SRR19"]["unit"] == "R. irregularis C2", "a survey run of C2 joins Phase 0's C2")
    check(by["SRR3"]["unit"] == "R. irregularis DAOM 197198" and by["SRR3"]["isolate"] == "Rhizophagus DAOM 197198",
          "DAOM 181602 joins DAOM 197198 through the A=B organism name")
    check(by["SRR17"]["unit"] == "R. irregularis A4", "a HiFi run of A4 (a Phase 0 run here) keeps its unit")
    check(by["SRR9"]["unit"] == "BEG34 B+" and by["SRR9"]["line"] == "B+", "a B+ run of BEG34 joins BEG34 B+")
    check(by["SRR21"]["unit"] != "MUCL 43194 hyphosphere" and by["SRR21"]["isolate"] == "Rhizophagus MUCL 43194",
          "a closed Phase 0 unit takes no new run, even of its isolate and line")
    check(by["SRR20"]["unit"] == "G. margarita BEG34" and by["SRR20"]["isolate"] == "Gigaspora BEG34",
          "a BEG34 run with no line gets a new unit, never a closed one (BEG34 JGI MT)")
    check(by["SRR5"]["isolate"] == "Geosiphon uo1" and by["SRR6"]["isolate"] == "Paraglomus Uo1"
          and by["SRR5"]["unit"] != by["SRR6"]["unit"], "the same name in two genera is two isolates")
    # no isolate, strain parts, overrides
    check(by["SRR7"]["isolate"] == "none" and by["SRR7"]["unit"] == "SAMN7 (fungus metagenome)",
          "no isolate: the BioSample is the unit")
    check(by["SRR10"]["isolate"] == "none" and "names a sample" in by["SRR10"]["isolate_from"],
          "'soil fungi' is no isolate")
    check(by["SRR11"]["unit"] == "Glomus sp. acp3", "the strain part of 'Glomus sp. acp3'")
    check(by["SRR12"]["isolate"] == "Rhizophagus MUCL 46240", "the strain part of a cf. name")
    check(by["SRR13"]["isolate"] == "Rhizophagus Sc2" and by["SRR14"]["isolate"] == "Rhizophagus Sc2",
          "isolate from {sample_prefix}, then lines.tsv folds Sc2a into Sc2")
    check(by["SRR13"]["line"] == "a" and by["SRR14"]["line"] == "",
          "lines.tsv gives Sc2a the line a and leaves the parent without one")
    check(by["SRR13"]["unit"] != by["SRR14"]["unit"],
          "a line of an isolate keeps its own unit, so it is called on its own")
    check("single spore line of Sc2" in by["SRR13"]["isolate_from"], "lines.tsv's source is recorded")
    check(by["SRR15"]["unit"] == "R. irregularis Sc2 SAMN15" and by["SRR15"]["line"] == "SAMN15",
          "line from {biosample}")
    check(by["SRR16"]["lab"] == "Somewhere lab" and by["SRR16"]["isolate"] == "Rhizophagus MUCL 43194",
          "lab override; the organism's words come off the hint")
    check(by["SRR18"]["prep"] == "total RNA" and by["SRR18"]["isolate"] == "Rhizophagus 09",
          "prep override; a leading 'isolate' comes off")
    # labs, prep, years
    check(by["SRR10"]["lab"] == "GEO PRJNA10" and "GEO submission" in by["SRR10"]["flags"], "a GEO placeholder")
    check(by["SRR11"]["lab"] == "WELLCOME SANGER INSTITUTE", "an unmapped center stands as it is")
    check(by["SRR3"]["prep"] == "poly-A" and by["SRR10"]["prep"] == "poly-A" and by["SRR16"]["prep"] == "total RNA"
          and by["SRR13"]["prep"] == "unstated" and by["SRR6"]["prep"] == "dna", "prep from LibrarySelection")
    check(by["SRR1"]["year"] == "1999" and by["SRR3"]["year"] == "" and by["SRR2"]["year"] == "2014",
          "years from Collection_Date")
    # flags
    check("shared between labs" in by["SRR2"]["flags"] and "shared between labs" in by["SRR1"]["flags"],
          "C2 is in two labs and isolates.tsv says it is one culture")
    check("more than one lab" in by["SRR3"]["flags"] and "shared between labs" not in by["SRR3"]["flags"],
          "DAOM 197198 is in two labs and no source says it is one, so it still asks for a check")
    check("plus one letter" not in by["SRR13"]["flags"],
          "Sc2a is not flagged as perhaps a line: lines.tsv settled it")
    # kinds
    check((by["SRR17"]["kind"], by["SRR17"]["platform"], by["SRR17"]["route"]) == ("DNA", "hifi", "none")
          and by["SRR2"]["route"] == "ssu" and by["SRR6"]["route"] == "ssu+singlem", "kind, platform and route")
    tsv1, md1 = (tmp / "survey" / "units.tsv").read_bytes(), (tmp / "survey" / "UNITS.md").read_bytes()
    check(list(csv.DictReader(io.StringIO(tsv1.decode()), delimiter="\t"))[0].keys() == set(U.COLS) or
          tsv1.decode().split("\n")[0].split("\t") == U.COLS, "units.tsv columns")
    md = md1.decode()
    check("| Rhizophagus C2 | Lausanne, Ottawa |" in md, "UNITS.md: isolates in more than one lab")
    check("## Settled in stage 1c" in md and "## Still to decide or check before the lock" in md
          and "GEO submission" in md, "UNITS.md: the settled and the open flags, in their own sections")
    make(tmp)
    check((tmp / "survey" / "units.tsv").read_bytes() == tsv1 and (tmp / "survey" / "UNITS.md").read_bytes() == md1,
          "a rerun gives the same files")
finally:
    shutil.rmtree(tmp, ignore_errors=True)

refused("an override of a Phase 0 run", "may not change a Phase 0 run",
        overrides=OVERRIDES + [("PRJNA1", "lab", "x", "y")])
refused("an unknown override field", "unknown field 'colour'", overrides=OVERRIDES + [("PRJNA7", "colour", "x", "y")])
refused("an override with no reason", "has no reason", overrides=OVERRIDES + [("PRJNA7", "lab", "x", " ")])
refused("an unknown Phase 0 unit", "is not in PHASE0_UNITS",
        phase0=PHASE0 + [("SRR7", "t1", "Mystery unit", "RNA", "short", "unstated", "", "JGI", "x")])
refused("a Phase 0 year the tables contradict", "Phase 0's year 1998",
        phase0=[("SRR1", "t3", "R. irregularis C2", "DNA", "short", "dna", "1998", "Ottawa", "C2")] + PHASE0[1:])
refused("a run missing from the run tables", "SRR5: not in the SRA run tables", drop=("SRR5",))

# ===================================================================== part 2 ===

real = (root / "phase0" / "inventory" / "runs_tagged.tsv").exists() and (root / "survey" / "runs.tsv").exists()
if real:
    tmp = Path(tempfile.mkdtemp())
    try:
        sv = tmp / "survey"
        sv.mkdir()
        for f in ("runs.tsv", "labs.tsv", "synonyms.tsv", "overrides.tsv", "lines.tsv", "isolates.tsv"):
            shutil.copy(root / "survey" / f, sv / f)
        with contextlib.redirect_stdout(io.StringIO()):
            rows = U.main(["--phase0", str(root / "phase0"), "--survey", str(sv)])
        survey = [r for r in csv.DictReader(open(root / "survey" / "runs.tsv"), delimiter="\t") if r["in_survey"] == "yes"]
        check([r["run"] for r in rows] == [r["run"] for r in survey], "every survey run has one row, in order")
        p0 = {}
        for t in U.PHASE0_TESTS:
            for r in csv.DictReader(open(root / "phase0" / t / "runs.tsv"), delimiter="\t"):
                p0.setdefault(r["run"], r)
        mine = [r for r in rows if r["run"] in p0]
        check(len(mine) == 153, f"Phase 0's 153 survey runs ({len(mine)}); 2 more are out as bacterial cultures")
        check(all(r["unit"] == p0[r["run"]]["unit"] and r["lab"] == p0[r["run"]]["lab"] for r in mine),
              "Phase 0's runs keep their units and labs")
        pairs = defaultdict(set)
        for r in mine:
            pairs[p0[r["run"]]["isolate"]].add(r["isolate"])
        check(all(len(v) == 1 for v in pairs.values()) and len({next(iter(v)) for v in pairs.values()}) == len(pairs),
              "Phase 0's isolates map one to one")
        sl1 = {r["run"] for r in rows if r["unit"] == "R. irregularis SL1" and r["bioproject"] == "PRJNA477348"}
        check(sl1 == {"SRR7418171", "SRR7418172"}, "SL1 takes PRJNA477348's DAOM 240409 runs (synonyms.tsv)")
        units = defaultdict(set)
        for r in rows:
            units[r["unit"]].add((r["isolate"], r["line"]) if r["isolate"] != "none" else (r["biosample"],))
        check(all(len(v) == 1 for v in units.values()), "each unit is one isolate and line, or one BioSample")
        committed = root / "survey" / "units.tsv"
        if committed.exists():
            check(committed.read_bytes() == (sv / "units.tsv").read_bytes(),
                  "the committed survey/units.tsv is what the script makes now")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

if fails:
    print("FAIL")
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("PASS: check_units (units, isolates, lines, labs, years and prep; Phase 0's runs; flags; refusals"
      + ("; and the real tables)" if real else "; phase0/ or survey/ not found, so part 2 skipped)"))
