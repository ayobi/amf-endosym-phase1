"""Check scripts/make_survey_runs.py v0.3 (PROTOCOL.md sections 2.1, 2.5, 3 and 6).

Part 1, synthetic inventory. Every group rule: shotgun DNA on short reads (WGS, Hi-C, a DNA metagenome with no
BioProject); HiFi from a Revio and from "HiFi" in a library name; a Sequel II run and a Nanopore run not stated
as HiFi; RNA on short reads, small RNA, RNA on long reads; RAD; single nucleus; amplicons; PRJNA277029's runs
as amplicons whatever their class; runs of the survey's groups with PCR or RT-PCR selection and at most
100 Mbp as amplicons, but not larger ones, other selections, or runs of other groups; an excluded run left out. Phase 0's runs: reused in full when the route
matches, mapping only when Phase 0's route was none, fetched otherwise; the read caps (20,000,000 spots,
1,000,000 HiFi reads) and the scaled bases and bytes. The order of section 6: shotgun DNA, then HiFi, by
BioProject and accession in natural order, then RNA by BioProject in random.Random(1).shuffle order, then the
runs not in the survey with no order number. A rerun gives the same files. Refusals: a class no rule takes,
a run that Phase 0 had as another kind, a Phase 0 route the survey does not use, two routes for one run, a run
missing from the run tables, a missing Phase 0 run list.

Part 2, Phase 0's real inventory (phase0/, the submodule, if present): the group counts are those of
PROTOCOL.md's table in 2.1, 704 runs are in the survey, 143 reuse Phase 0's outputs in full and the 10 that
Phase 0 mapped only are T1's JGI metatranscriptomes; 76 runs fall to the amplicon rule and survey/regroup.tsv
takes out 31 more; the committed
survey/runs.tsv is what the script makes now.

Needs only Python.
"""
import contextlib
import csv
import io
import random
import re
import shutil
import sys
import tempfile
from collections import Counter
from pathlib import Path

here = Path(__file__).resolve().parent
root = here.parent
sys.path.insert(0, str(root / "scripts"))
import make_survey_runs as S  # noqa: E402

fails = []


def check(cond, msg):
    if not cond:
        fails.append(msg)


INV_COLS = ["run", "bioproject", "biosample", "experiment", "organism", "strategy", "source", "selection", "layout",
            "platform", "instrument", "bases", "library_name", "sample_name", "center", "release", "input_file",
            "found_in", "data_class", "platform_group", "rna_prep", "amplicon_target", "screen_value", "reason", "role",
            "review_flag", "override_note", "culture_hint", "isolate_hint", "pair_hint"]
TAB_COLS = ["Run", "Bases", "AvgSpotLen", "Bytes", "SRA Study", "Library Name", "LibrarySelection"]
P0_COLS = ["run", "unit", "control_id", "scored", "kind", "platform", "prep", "layout", "bioproject", "year", "lab",
           "isolate", "route"]

# run, bioproject, data_class, platform_group, rna_prep, instrument, library, spots, spot length, role, study
CASES = [
    ("SRR10", "PRJNA1", "wgs_short", "short", "", "NovaSeq 6000", "lib", 30_000_000, 300, "screen", "SRP1"),
    ("SRR9", "PRJNA1", "hic", "short", "", "NextSeq 500", "hic", 5_000_000, 300, "screen", "SRP1"),
    ("SRR8", "", "dna_metagenome", "short", "", "HiSeq 2500", "mg", 1_000_000, 200, "screen", "SRP9"),
    ("SRR20", "PRJNA5", "wgs_long", "long", "", "Revio", "G.margaritaHifi", 2_000_000, 15_000, "screen", "SRP5"),
    ("SRR21", "PRJNA5", "wgs_long", "long", "", "Sequel II", "HiFiA4Rhiir", 500_000, 12_000, "screen", "SRP5"),
    ("SRR22", "PRJNA6", "wgs_long", "long", "", "Sequel II", "C3_Seq_1", 300_000, 4_500, "screen", "SRP6"),
    ("SRR23", "PRJNA6", "wgs_long", "long", "", "MinION", "ont", 300_000, 9_000, "screen", "SRP6"),
    ("SRR30", "PRJNA7", "rna", "short", "unknown", "HiSeq 2500", "r1", 25_000_000, 200, "screen", "SRP7"),
    ("SRR31", "PRJNA7", "rna", "short", "polyA", "HiSeq 2500", "r2", 10_000_000, 200, "screen", "SRP7"),
    ("SRR32", "PRJNA8", "rna", "short", "unknown", "HiSeq 2500", "r3", 10_000_000, 100, "screen", "SRP8"),
    ("SRR33", "PRJNA9", "rna", "short", "unknown", "NovaSeq 6000", "r4", 10_000_000, 300, "screen", "SRP10"),
    ("SRR34", "PRJNA10", "rna", "short", "unknown", "NovaSeq 6000", "r5", 1_000_000, 300, "screen", "SRP11"),
    ("SRR35", "PRJNA11", "rna", "short", "small_rna", "HiSeq 2500", "s", 1_000_000, 50, "screen", "SRP12"),
    ("SRR36", "PRJNA12", "rna", "long", "unknown", "MinION", "o", 100_000, 1_000, "screen", "SRP13"),
    ("SRR40", "PRJNA13", "rad_reduced", "short", "", "HiSeq 2500", "rad", 2_000_000, 200, "screen", "SRP14"),
    ("SRR41", "PRJNA14", "single_nucleus_wga", "short", "", "HiSeq 2500", "sn", 2_000_000, 200, "screen", "SRP15"),
    ("SRR42", "PRJNA15", "amplicon", "short", "", "MiSeq", "16S", 50_000, 600, "screen", "SRP16"),
    ("SRR43", "PRJNA277029", "wgs_short", "short", "", "HiSeq 2500", "A1 ARP gene", 1_000, 300, "screen", "SRP17"),
    ("SRR44", "PRJNA16", "wgs_short", "short", "", "HiSeq 2500", "x", 1_000, 300, "excluded", "SRP18"),
    ("SRR50", "PRJNA20", "rna", "short", "unknown", "NovaSeq 6000", "soil", 60_000, 500, "screen", "SRP20"),
    ("SRR51", "PRJNA21", "rna", "short", "unknown", "HiSeq 2500", "big", 2_000_000, 300, "screen", "SRP21"),
    ("SRR52", "PRJNA22", "wgs_short", "short", "", "454 GS FLX", "mg", 20_000, 400, "screen", "SRP22"),
    ("SRR53", "PRJNA23", "rad_reduced", "short", "", "HiSeq 2500", "rad2", 100_000, 200, "screen", "SRP23"),
    ("SRR54", "PRJNA24", "rna", "short", "unknown", "HiSeq 2500", "small", 100_000, 200, "screen", "SRP24"),
]
SELECTION = {"SRR50": "PCR", "SRR51": "RT-PCR", "SRR52": "PCR", "SRR53": "PCR", "SRR54": "cDNA", "SRR30": "PCR"}
EXPECT = {"SRR10": "shotgun DNA, short reads", "SRR9": "shotgun DNA, short reads", "SRR8": "shotgun DNA, short reads",
          "SRR20": "HiFi", "SRR21": "HiFi", "SRR22": "long reads not stated as HiFi",
          "SRR23": "long reads not stated as HiFi", "SRR30": "RNA, short reads", "SRR31": "RNA, short reads",
          "SRR32": "RNA, short reads", "SRR33": "RNA, short reads", "SRR34": "RNA, short reads",
          "SRR35": "small RNA", "SRR36": "RNA, not short reads", "SRR40": "RAD", "SRR41": "single nucleus or WGA",
          "SRR42": "amplicon", "SRR43": "amplicon filed as WGS or RNA-Seq",
          "SRR50": "amplicon filed as WGS or RNA-Seq", "SRR51": "RNA, short reads",
          "SRR52": "amplicon filed as WGS or RNA-Seq", "SRR53": "RAD", "SRR54": "RNA, short reads"}
# Phase 0's run lists: test, run, kind, platform, route
PHASE0 = [("t1", "SRR21", "DNA", "hifi", "none"), ("t1", "SRR30", "RNA", "short", "none"),
          ("t1", "SRR9", "DNA", "short", "ssu+singlem"), ("t3", "SRR9", "DNA", "short", "ssu+singlem"),
          ("t3", "SRR31", "RNA", "short", "ssu"), ("t2", "SRR77", "DNA", "short", "ssu+singlem"),
          ("t5", "SRR78", "RNA", "short", "ssu")]


def write_phase0(d, cases=CASES, phase0=PHASE0, drop_from_tables=()):
    (d / "inventory").mkdir(parents=True)
    with open(d / "inventory" / "runs_tagged.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=INV_COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for run, bp, dc, pg, prep, inst, lib, spots, length, role, study in cases:
            row = {c: "" for c in INV_COLS}
            row.update(run=run, bioproject=bp, biosample="SAMN" + run[3:], organism="Rhizophagus irregularis",
                       layout="PAIRED", platform="ILLUMINA", instrument=inst, bases=str(spots * length),
                       library_name=lib, data_class=dc, platform_group=pg, rna_prep=prep, role=role)
            w.writerow(row)
    tables = {"A": [], "B": [], "C": []}
    for i, (run, bp, dc, pg, prep, inst, lib, spots, length, role, study) in enumerate(cases):
        if run in drop_from_tables:
            continue
        tables["ABC"[i % 3]].append({"Run": run, "Bases": str(spots * length), "AvgSpotLen": str(length),
                                     "Bytes": str(spots * length // 2), "SRA Study": study, "Library Name": lib,
                                     "LibrarySelection": SELECTION.get(run, "RANDOM")})
    for k, rows in tables.items():
        with open(d / "inventory" / f"SraRunTable_{k}.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=TAB_COLS)
            w.writeheader()
            w.writerows(rows)
    for t in S.PHASE0_TESTS:
        (d / t).mkdir()
        with open(d / t / "runs.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=P0_COLS, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for test, run, kind, platform, route in phase0:
                if test == t:
                    w.writerow({**{c: "" for c in P0_COLS}, "run": run, "kind": kind, "platform": platform,
                                "route": route})


def make(d, out, survey=None):
    """Run the script. survey is the folder of hand tables; by default the output folder, which has none."""
    out.mkdir(parents=True, exist_ok=True)
    with contextlib.redirect_stdout(io.StringIO()):
        return S.main(["--phase0", str(d), "--survey", str(survey or out), "--out", str(out)])


def refused(name, expect, **kw):
    t = Path(tempfile.mkdtemp())
    try:
        write_phase0(t / "p0", **kw)
        try:
            make(t / "p0", t / "out")
            fails.append(f"refusal, {name}: the script went on")
        except (ValueError, FileNotFoundError) as e:
            check(expect in str(e), f"refusal, {name}: message {e!r} does not say {expect!r}")
            check(not (t / "out" / "runs.tsv").exists(), f"refusal, {name}: something was written")
    finally:
        shutil.rmtree(t, ignore_errors=True)


# ===================================================================== part 1 ===

check(S.__version__ == "0.3", "make_survey_runs.py is v0.3")
check(S.AMPLICON_SELECTIONS == {"PCR", "RT-PCR"} and S.AMPLICON_MAX_BASES == 100_000_000, "the amplicon rule (2.1)")
check([g for g, inside, _ in S.GROUPS if inside] == ["shotgun DNA, short reads", "HiFi", "RNA, short reads"],
      "the survey's groups are shotgun DNA, HiFi and RNA on short reads (2.1)")
check(S.SHORT_SPOTS == 20_000_000 and S.HIFI_READS == 1_000_000, "the read caps of Phase 0 entries 5 and 9")
check(sorted(["SRR10", "SRR9", "SRR100", "ERR2"], key=S.acc_key) == ["ERR2", "SRR9", "SRR10", "SRR100"],
      "accessions in natural order")

tmp = Path(tempfile.mkdtemp())
try:
    write_phase0(tmp / "p0")
    rows = make(tmp / "p0", tmp / "out")
    by = {r["run"]: r for r in rows}
    check("SRR44" not in by, "an excluded run is left out")
    check(len(rows) == len(CASES) - 1, "every screen run is in the table once")
    for run, g in EXPECT.items():
        check(by[run]["group"] == g, f"{run}: group {by[run]['group']!r}, expected {g!r}")
        inside = g in ("shotgun DNA, short reads", "HiFi", "RNA, short reads")
        check(by[run]["in_survey"] == ("yes" if inside else "no"), f"{run}: in_survey")
        check(bool(by[run]["order"]) == inside, f"{run}: an order number only for the survey's runs")
    # Phase 0's outputs
    check(by["SRR9"]["reuse"] == "full" and by["SRR9"]["phase0_tests"] == "t1;t3", "Hi-C run reused in full")
    check(by["SRR21"]["reuse"] == "full" and by["SRR21"]["phase0_route"] == "none", "HiFi run mapped only: full")
    check(by["SRR30"]["reuse"] == "mapping", "an RNA run Phase 0 only mapped: mapping")
    check(by["SRR31"]["reuse"] == "full", "an RNA run with the SSU route: full")
    check(by["SRR10"]["reuse"] == "" and by["SRR10"]["phase0_tests"] == "", "a new run")
    # what to fetch
    check(by["SRR10"]["fetch_spots"] == 20_000_000 and by["SRR10"]["fetch_bases"] == 6_000_000_000
          and by["SRR10"]["fetch_bytes"] == 3_000_000_000, "a short-read run is capped at 20,000,000 spots")
    check(by["SRR8"]["fetch_spots"] == 1_000_000 and by["SRR8"]["fetch_bases"] == 200_000_000,
          "a run under the cap is fetched whole")
    check(by["SRR20"]["fetch_spots"] == 1_000_000 and by["SRR20"]["fetch_bases"] == 15_000_000_000,
          "a HiFi run is capped at 1,000,000 reads")
    check(by["SRR30"]["fetch_spots"] == 20_000_000, "a mapping-only run is fetched again")
    check(by["SRR9"]["fetch_spots"] == 0 and by["SRR21"]["fetch_spots"] == 0, "runs reused in full are not fetched")
    check(all(r["fetch_spots"] == 0 for r in rows if r["in_survey"] == "no"), "nothing outside the survey is fetched")
    # order (section 6)
    survey = [r for r in rows if r["in_survey"] == "yes"]
    check([r["order"] for r in survey] == list(range(1, len(survey) + 1)), "order numbers 1 to n, in table order")
    check(rows[:len(survey)] == survey, "the survey's runs come first")
    check([r["run"] for r in survey[:5]] == ["SRR9", "SRR10", "SRR8", "SRR20", "SRR21"],
          "shotgun DNA by BioProject and natural accession (no BioProject sorts by its SRA Study), then HiFi")
    rna = {"PRJNA7": ["SRR30", "SRR31"], "PRJNA8": ["SRR32"], "PRJNA9": ["SRR33"], "PRJNA10": ["SRR34"],
           "PRJNA21": ["SRR51"], "PRJNA24": ["SRR54"]}
    projects = sorted(rna)
    random.Random(1).shuffle(projects)
    want = [run for p in projects for run in rna[p]]
    check([r["run"] for r in survey[5:]] == want, "RNA by BioProject in random.Random(1).shuffle order")
    check([r["group"] for r in rows[len(survey):]] ==
          [g for g, inside, _ in S.GROUPS if not inside for r in rows if r["group"] == g and r["in_survey"] == "no"],
          "the runs not in the survey follow, by group")
    # files, and a rerun
    tsv1, md1 = (tmp / "out" / "runs.tsv").read_bytes(), (tmp / "out" / "RUNS.md").read_bytes()
    back = list(csv.DictReader(io.StringIO(tsv1.decode()), delimiter="\t"))
    check([r["run"] for r in back] == [r["run"] for r in rows] and list(back[0]) == S.COLS, "runs.tsv as built")
    md = md1.decode()
    check("| **Total** | **23** | | **12** | |" in md, "RUNS.md: totals")
    check("- 2: " + S.AMPLICON_RULE in md and "- 1: " + S.AMPLICON_AS_WGS["PRJNA277029"] in md,
          "RUNS.md: the amplicons filed as WGS or RNA-Seq, by reason")
    check(by["SRR50"]["why"] == S.AMPLICON_RULE and by["SRR43"]["why"] == S.AMPLICON_AS_WGS["PRJNA277029"],
          "each amplicon run says why")
    check("| shotgun DNA, short reads | 3 | 1 (and 1 run with none) | yes |" in md, "RUNS.md: no BioProject counted")
    check("| RNA, short reads | 7 | 6 | yes |" in md, "RUNS.md: RNA's BioProjects")
    check("| RNA, short reads | 7 | 1 | 1 | 6 |" in md, "RUNS.md: reuse and fetch for RNA")
    make(tmp / "p0", tmp / "out")
    check((tmp / "out" / "runs.tsv").read_bytes() == tsv1 and (tmp / "out" / "RUNS.md").read_bytes() == md1,
          "a rerun gives the same files")
finally:
    shutil.rmtree(tmp, ignore_errors=True)

other = [c for c in CASES if c[0] != "SRR10"] + [("SRR10", "PRJNA1", "other", "short", "", "x", "l", 10, 100,
                                                    "screen", "SRP1")]
refused("a class no rule takes", "no group for data_class 'other'", cases=other)
refused("another kind in Phase 0", "Phase 0's t1 has it as RNA short",
        phase0=PHASE0 + [("t1", "SRR10", "RNA", "short", "ssu")])
refused("a route the survey does not use", "is not the survey's ssu",
        phase0=[p for p in PHASE0 if p[1] != "SRR31"] + [("t3", "SRR31", "RNA", "short", "ssu+singlem")])
refused("two routes for one run", "different routes",
        phase0=[p for p in PHASE0 if p[1] != "SRR9"] + [("t1", "SRR9", "DNA", "short", "ssu+singlem"),
                                                        ("t3", "SRR9", "DNA", "short", "none")])
refused("a run missing from the run tables", "SRR33: not in the SRA run tables", drop_from_tables=("SRR33",))
t = Path(tempfile.mkdtemp())
try:
    write_phase0(t / "p0")
    (t / "p0" / "t5" / "runs.tsv").unlink()
    try:
        make(t / "p0", t / "out")
        fails.append("refusal, a missing run list: the script went on")
    except FileNotFoundError as e:
        check("t5/runs.tsv is missing" in str(e), f"refusal, a missing run list: {e!r}")
finally:
    shutil.rmtree(t, ignore_errors=True)

# regroup.tsv: a hand table moves named runs, BioSamples and BioProjects, and every line must be used
t = Path(tempfile.mkdtemp())
try:
    write_phase0(t / "p0")
    hand = t / "hand"
    hand.mkdir()
    (hand / "regroup.tsv").write_text(
        "accession\tgroup\tsource\n"
        "SRR10\tnot AMF material\tits paper says the sample is a bacterial culture\n"
        f"{by['SRR31']['biosample']}\tsingle nucleus or WGA\tthe project record says the DNA was amplified\n"
        "PRJNA7\tamplicon\tthe project record says every library is an amplicon\n")
    rows2 = make(t / "p0", t / "out", survey=hand)
    by2 = {r["run"]: r for r in rows2}
    check(by2["SRR10"]["group"] == "not AMF material" and by2["SRR10"]["in_survey"] == "no",
          "regroup.tsv moves a run by its accession, and it leaves the survey")
    check("bacterial culture" in by2["SRR10"]["why"], "the run's why is regroup.tsv's source")
    check(by2["SRR31"]["group"] == "single nucleus or WGA", "regroup.tsv moves a run by its BioSample")
    check(by2["SRR30"]["group"] == "amplicon" and by2["SRR31"]["group"] == "single nucleus or WGA",
          "a BioSample line beats the BioProject line for that run, and the project line moves the rest")
    check(by2["SRR9"]["group"] == "shotgun DNA, short reads", "a run no line names is untouched")
finally:
    shutil.rmtree(t, ignore_errors=True)

for name, line, expect in (
        ("an unknown group", "SRR10\tfungal material\tbecause", "unknown group"),
        ("no source", "SRR10\tamplicon\t", "has no source"),
        ("an accession no screen run has", "SRR999999\tamplicon\tbecause", "no screen run matches")):
    t = Path(tempfile.mkdtemp())
    try:
        write_phase0(t / "p0")
        hand = t / "hand"
        hand.mkdir()
        (hand / "regroup.tsv").write_text("accession\tgroup\tsource\n" + line + "\n")
        try:
            make(t / "p0", t / "out", survey=hand)
            fails.append(f"refusal, regroup.tsv with {name}: the script went on")
        except ValueError as e:
            check(expect in str(e), f"refusal, regroup.tsv with {name}: message {e!r} does not say {expect!r}")
    finally:
        shutil.rmtree(t, ignore_errors=True)

# ===================================================================== part 2 ===

phase0 = root / "phase0"
real = (phase0 / "inventory" / "runs_tagged.tsv").exists()
if real:
    tmp = Path(tempfile.mkdtemp())
    try:
        rows = make(phase0, tmp, survey=root / "survey")
        n = Counter(r["group"] for r in rows)
        protocol = {"shotgun DNA, short reads": "Shotgun DNA, short reads", "HiFi": "HiFi long reads",
                    "RNA, short reads": "RNA, short reads", "RAD": "RAD",
                    "long reads not stated as HiFi": "Long reads not stated as HiFi",
                    "single nucleus or WGA": "Single nucleus", "small RNA": "Small RNA",
                    "RNA, not short reads": "RNA, not short reads", "amplicon": "Amplicons |",
                    "amplicon filed as WGS or RNA-Seq": "Amplicons filed as WGS or RNA-Seq",
                    "not AMF material": "Not AMF material"}
        text = (root / "PROTOCOL.md").read_text()
        for g, label in protocol.items():
            m = re.search(r"^\| " + re.escape(label.rstrip(" |")) + r"[^|]*\| ([\d,]+) \|", text, re.M)
            check(m is not None and int(m.group(1).replace(",", "")) == n[g],
                  f"PROTOCOL.md 2.1 gives {g} as {m.group(1) if m else 'nothing'}; the inventory has {n[g]}")
        check(len(rows) == 4907 and sum(n.values()) == 4907, "the 4,907 screen runs")
        survey = [r for r in rows if r["in_survey"] == "yes"]
        check(len(survey) == 704, "704 runs in the survey")
        check(sum(1 for r in rows if r["why"] == S.AMPLICON_RULE) == 76, "76 runs fall to the amplicon rule")
        reuse = Counter(r["reuse"] for r in survey)
        check(reuse["full"] == 143 and reuse["mapping"] == 10, f"Phase 0's outputs: {dict(reuse)}")
        jgi = {f"SRR624969{i}" for i in (8, 9)} | {"SRR6249700", "SRR6249701"} | {f"SRR900209{i}" for i in range(4, 10)}
        check({r["run"] for r in survey if r["reuse"] == "mapping"} == jgi, "the mapped-only runs are T1's JGI runs")
        check(sum(1 for r in survey if r["fetch_spots"]) == 561, "561 runs to fetch")
        hand = [r for r in rows if r["group"] == "not AMF material"]
        check({r["run"] for r in hand} == {"SRR23819454", "SRR23819455", "SRR23819564", "SRR23819565"},
              "the 4 runs out as not AMF material are PRJNA943439's two bacterial genomes")
        wga = [r for r in rows if r["bioproject"] == "PRJEB11767"]
        check(len(wga) == 29 and {r["group"] for r in wga} == {"single nucleus or WGA"},
              "PRJEB11767's 29 runs are out as whole-genome amplified")
        committed = root / "survey" / "runs.tsv"
        if committed.exists():
            check(committed.read_bytes() == (tmp / "runs.tsv").read_bytes(),
                  "the committed survey/runs.tsv is what the script makes now")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

if fails:
    print("FAIL")
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("PASS: check_survey_runs (every group rule, Phase 0's outputs, the caps, the order, refusals"
      + ("; and Phase 0's inventory against PROTOCOL.md 2.1)" if real else "; phase0/ not found, so part 2 skipped)"))
