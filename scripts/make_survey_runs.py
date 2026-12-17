#!/usr/bin/env python3
"""Sort the survey's runs into groups (Phase 1 PROTOCOL.md, sections 2.1, 2.5, 3 and 6).

Reads Phase 0's locked inventory from the submodule phase0/ (inventory/runs_tagged.tsv and the three SRA run
tables), and Phase 0's run lists (t1/, t2/, t3/ and t5/ runs.tsv). Only runs with role "screen" are taken:
4,907 on the lock date. Each goes in exactly one group by the rules below; a run that fits none stops the
script, so nothing is dropped without a reason.

Groups, in this order (PROTOCOL.md 2.1):
  shotgun DNA, short reads       wgs_short, hic or dna_metagenome on short reads       in the survey
  HiFi                           DNA on long reads, from a Revio, or "HiFi" in the     in the survey
                                 library name
  RNA, short reads               rna on short reads, not small RNA                     in the survey
  RAD                            rad_reduced                                           deferred (2.4)
  long reads not stated as HiFi  DNA on other long reads (PacBio CLR, Nanopore)        no
  single nucleus or WGA          single_nucleus_wga                                    no
  small RNA                      rna with rna_prep small_rna                           no
  RNA, not short reads           rna on long or other platforms                        no
  amplicon                       amplicon                                              no
  amplicon filed as WGS or       PRJNA277029 (Phase 0 entry 13, choice 3), any class;  no
  RNA-Seq                        and any run that would be shotgun DNA, HiFi or RNA
                                 on short reads but whose SRA LibrarySelection is PCR
                                 or RT-PCR and that holds 100 Mbp or less
  not AMF material               the sample is not the fungus: a bacterial culture    no
                                 filed under an AMF name (survey/regroup.tsv)

survey/regroup.tsv moves named runs, BioSamples or BioProjects to another group, each with its source: the
SRA labels of a few runs do not say what the run holds, and stage 1c read their records and papers
(survey/DECISIONS.md). It is read before every other rule.

For each run in the survey:
  phase0_tests, phase0_route  the Phase 0 tests that processed it with the full index, and their route
  reuse                       full: Phase 0's per-run outputs are used again (same reads, index, rules);
                              mapping: Phase 0 mapped it only (route none), so the survey runs its route;
                              blank: Phase 0 did not process it
  fetch_spots, fetch_bases,   what has to be fetched: the first 20,000,000 spots of a short-read run, the
  fetch_bytes                 first 1,000,000 reads of a HiFi run (entries 5 and 9); 0 when reuse is full.
                              Bases and bytes are the run's, scaled by the share of spots fetched; bytes are
                              the size SRA stores
  order                       section 6: shotgun DNA, then HiFi, each by BioProject then run accession;
                              then RNA, BioProject by BioProject in random.Random(1).shuffle of the sorted
                              BioProjects, runs by accession. A run with no BioProject is grouped by its
                              SRA Study.

Writes survey/runs.tsv (every screen run: the survey's runs in order, then the rest) and survey/RUNS.md.
Nothing else is read or written. Needs only Python.

Usage:
  python scripts/make_survey_runs.py [--phase0 phase0] [--survey survey] [--out survey]
"""

import argparse
import csv
import hashlib
import random
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

__version__ = "0.3"

SHORT_SPOTS = 20_000_000   # Phase 0 entry 5
HIFI_READS = 1_000_000     # Phase 0 entry 9
AMPLICON_AS_WGS = {"PRJNA277029": "PCR amplicons of four fungal genes (Phase 0 entry 13, choice 3)"}
AMPLICON_SELECTIONS = {"PCR", "RT-PCR"}   # with at most AMPLICON_MAX_BASES: community amplicons (PROTOCOL.md 2.1)
AMPLICON_MAX_BASES = 100_000_000
AMPLICON_RULE = ("PCR or RT-PCR selection and at most 100 Mbp: community amplicons filed as RNA-Seq or WGS "
                 "(PROTOCOL.md 2.1)")
DNA_CLASSES = {"wgs_short", "hic", "dna_metagenome", "wgs_long"}

GROUPS = [  # group, in the survey, why (PROTOCOL.md 2.1)
    ("shotgun DNA, short reads", True, "what Phase 0 tested"),
    ("HiFi", True, "mapped lineages only (PROTOCOL.md 4.1)"),
    ("RNA, short reads", True, "presence only (PROTOCOL.md 2.3)"),
    ("RAD", False, "deferred: no RAD run is known to come from a positive isolate (PROTOCOL.md 2.4)"),
    ("long reads not stated as HiFi", False, "the caller takes long reads only as HiFi (Phase 0 entry 13)"),
    ("single nucleus or WGA", False, "uninformative (Phase 0 section 2): sorting nuclei strips cytoplasmic bacteria"),
    ("small RNA", False, "uninformative (Phase 0 section 2)"),
    ("RNA, not short reads", False, "neither short reads nor HiFi"),
    ("amplicon", False, "the caller never runs on amplicons (Phase 0 entry 13)"),
    ("amplicon filed as WGS or RNA-Seq", False, "amplicons filed as WGS or RNA-Seq (PROTOCOL.md 2.1)"),
    ("not AMF material", False, "the sample is not the fungus (PROTOCOL.md 2.1, stage 1c)"),
]
GROUP_INFO = {g: (inside, why) for g, inside, why in GROUPS}
WANTED_ROUTE = {"shotgun DNA, short reads": "ssu+singlem", "HiFi": "none", "RNA, short reads": "ssu"}
PHASE0_KIND = {"shotgun DNA, short reads": ("DNA", "short"), "HiFi": ("DNA", "hifi"), "RNA, short reads": ("RNA", "short")}
PHASE0_TESTS = ["t1", "t2", "t3", "t5"]

COLS = ["order", "run", "group", "in_survey", "why", "bioproject", "study", "biosample", "organism", "data_class",
        "platform_group", "platform", "instrument", "library_name", "selection", "layout", "spots", "bases", "bytes",
        "phase0_tests", "phase0_route", "reuse", "fetch_spots", "fetch_bases", "fetch_bytes"]


def acc_key(acc):
    """Accessions in natural order: SRR9002094 before SRR10215375."""
    m = re.fullmatch(r"([A-Za-z]*)(\d+)", acc)
    return (m.group(1), int(m.group(2)), "") if m else (acc, 0, acc)


def group_of(r, regroup=None):
    """(group, why) of one inventory row (runs_tagged.tsv columns plus library_name, selection and bases);
    stops on a row that fits no group. regroup is {accession: (group, source)} from survey/regroup.tsv, by
    run, BioSample or BioProject, and comes before every other rule."""
    for acc in (r["run"], r["biosample"], r["bioproject"]):
        if regroup and acc in regroup:
            return regroup[acc]
    if r["bioproject"] in AMPLICON_AS_WGS:
        return "amplicon filed as WGS or RNA-Seq", AMPLICON_AS_WGS[r["bioproject"]]
    g = base_group(r)
    if (GROUP_INFO[g][0] and r["selection"] in AMPLICON_SELECTIONS and int(r["bases"]) <= AMPLICON_MAX_BASES):
        return "amplicon filed as WGS or RNA-Seq", AMPLICON_RULE
    return g, GROUP_INFO[g][1]


def base_group(r):
    """The group from the inventory's labels alone."""
    dc, pg = r["data_class"], r["platform_group"]
    if dc == "amplicon":
        return "amplicon"
    if dc == "single_nucleus_wga":
        return "single nucleus or WGA"
    if dc == "rad_reduced":
        return "RAD"
    if dc == "rna":
        if r["rna_prep"] == "small_rna":
            return "small RNA"
        return "RNA, short reads" if pg == "short" else "RNA, not short reads"
    if dc in DNA_CLASSES:
        if pg == "short":
            return "shotgun DNA, short reads"
        if pg == "long":
            hifi = r["instrument"] == "Revio" or "hifi" in r["library_name"].lower()
            return "HiFi" if hifi else "long reads not stated as HiFi"
    raise ValueError(f"{r['run']}: no group for data_class {dc!r} on platform_group {pg!r}")


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def md5(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def run_tables(inv):
    """{run: row} from the three SRA run tables; the first table that has a run gives it (as tag_runs.py merges)."""
    rows = {}
    for f in ("A", "B", "C"):
        with open(inv / f"SraRunTable_{f}.csv", newline="") as fh:
            for r in csv.DictReader(fh):
                rows.setdefault(r["Run"], r)
    return rows


def phase0_runs(phase0):
    """{run: [(test, kind, platform, route)]} from Phase 0's run lists."""
    out = defaultdict(list)
    for t in PHASE0_TESTS:
        p = phase0 / t / "runs.tsv"
        if not p.exists():
            raise FileNotFoundError(f"{p} is missing: is phase0/ Phase 0 at commit 0d6a641?")
        for r in read_tsv(p):
            out[r["run"]].append((t, r["kind"], r["platform"], r["route"]))
    return out


def read_regroup(survey):
    """{accession: (group, source)} from survey/regroup.tsv; stops on an unknown group or a missing source.
    A folder without the file regroups nothing, which is what the synthetic tests use."""
    out = {}
    if not (survey / "regroup.tsv").exists():
        return out
    for r in read_tsv(survey / "regroup.tsv"):
        if r["group"] not in GROUP_INFO:
            raise ValueError(f"regroup.tsv: unknown group {r['group']!r} for {r['accession']}")
        if not r["source"].strip():
            raise ValueError(f"regroup.tsv: {r['accession']} has no source")
        out[r["accession"]] = (r["group"], r["source"])
    return out


def build(phase0, survey):
    """The survey's runs table: a list of dicts with COLS, in the order of PROTOCOL.md section 6."""
    inv = phase0 / "inventory"
    tables = run_tables(inv)
    done = phase0_runs(phase0)
    regroup = read_regroup(survey)
    used = set()
    rows = []
    for r in read_tsv(inv / "runs_tagged.tsv"):
        if r["role"] != "screen":
            continue
        run = r["run"]
        if run not in tables:
            raise ValueError(f"{run}: not in the SRA run tables")
        st = tables[run]
        r = dict(r, library_name=st.get("Library Name", ""), selection=st.get("LibrarySelection", ""),
                 bases=st["Bases"])
        g, why = group_of(r, regroup)
        used.update({r["run"], r["biosample"], r["bioproject"]} & set(regroup))
        inside = GROUP_INFO[g][0]
        bases, length = int(st["Bases"]), float(st["AvgSpotLen"])
        if bases <= 0 or length <= 0:
            raise ValueError(f"{run}: no bases or spot length in the run tables")
        spots = round(bases / length)
        nbytes = int(st["Bytes"]) if st.get("Bytes") else 0
        row = {"order": "", "run": run, "group": g, "in_survey": "yes" if inside else "no", "why": why,
               "bioproject": r["bioproject"], "study": st.get("SRA Study", ""), "biosample": r["biosample"],
               "organism": r["organism"], "data_class": r["data_class"], "platform_group": r["platform_group"],
               "platform": r["platform"], "instrument": r["instrument"], "library_name": r["library_name"],
               "selection": r["selection"], "layout": r["layout"], "spots": spots, "bases": bases, "bytes": nbytes,
               "phase0_tests": "", "phase0_route": "", "reuse": "", "fetch_spots": 0, "fetch_bases": 0,
               "fetch_bytes": 0}
        if run in done:
            tests = done[run]
            routes = {x[3] for x in tests}
            if len(routes) != 1:
                raise ValueError(f"{run}: Phase 0's tests gave it different routes {sorted(routes)}")
            row["phase0_tests"] = ";".join(sorted({x[0] for x in tests}))
            row["phase0_route"] = route = routes.pop()
            if inside:
                for t, kind, platform, _ in tests:
                    if (kind, platform) != PHASE0_KIND[g]:
                        raise ValueError(f"{run}: Phase 0's {t} has it as {kind} {platform}, the survey as {g}")
                if route == WANTED_ROUTE[g]:
                    row["reuse"] = "full"
                elif route == "none":
                    row["reuse"] = "mapping"
                else:
                    raise ValueError(f"{run}: Phase 0's route {route} is not the survey's {WANTED_ROUTE[g]}")
        if inside and row["reuse"] != "full":
            cap = HIFI_READS if g == "HiFi" else SHORT_SPOTS
            n = min(spots, cap)
            row["fetch_spots"] = n
            row["fetch_bases"] = round(bases * n / spots)
            row["fetch_bytes"] = round(nbytes * n / spots)
        rows.append(row)
    if set(regroup) - used:
        raise ValueError(f"regroup.tsv: no screen run matches {sorted(set(regroup) - used)}")
    return order(rows)


def order(rows):
    """PROTOCOL.md section 6: shotgun DNA, then HiFi, then RNA by BioProject in a seeded random order; the
    runs not in the survey follow, by group, BioProject and run, with no order number."""
    def project(r):
        return r["bioproject"] or f"no BioProject: {r['study'] or r['run']}"

    def by_project(rs):
        return sorted(rs, key=lambda r: (project(r), acc_key(r["run"])))

    groups = defaultdict(list)
    for r in rows:
        groups[r["group"]].append(r)
    first = by_project(groups["shotgun DNA, short reads"]) + by_project(groups["HiFi"])
    rna = defaultdict(list)
    for r in groups["RNA, short reads"]:
        rna[project(r)].append(r)
    projects = sorted(rna)
    random.Random(1).shuffle(projects)
    survey = first + [r for p in projects for r in sorted(rna[p], key=lambda r: acc_key(r["run"]))]
    for i, r in enumerate(survey, 1):
        r["order"] = i
    rest = [r for g, inside, _ in GROUPS if not inside for r in by_project(groups[g])]
    return survey + rest


def regroup_sources(rows):
    """(group, source) of the rows whose group came from survey/regroup.tsv: their why is not a group's own."""
    own = {why for _, _, why in GROUPS} | {AMPLICON_RULE} | set(AMPLICON_AS_WGS.values())
    return {(r["group"], r["why"]) for r in rows if r["why"] not in own}


def summary(rows, phase0, inputs):
    """RUNS.md."""
    def gbp(x):
        return f"{x / 1e9:,.1f}"

    def tb(x):
        return f"{x / 1e12:,.2f}"

    lines = ["# The survey's runs", "",
             f"Made by `scripts/make_survey_runs.py` v{__version__} from Phase 0's locked inventory "
             f"(phase0/ at commit `{commit(phase0)}`). Rules: PROTOCOL.md sections 2.1, 2.5, 3 and 6.", "",
             "## Inputs", "", "| File | md5 |", "|---|---|"]
    lines += [f"| `phase0/{p}` | `{h}` |" for p, h in inputs]
    lines += ["", "## Groups", "",
              "| Group | Runs | BioProjects | In the survey | Why |", "|---|---|---|---|---|"]
    for g, inside, why in GROUPS:
        rs = [r for r in rows if r["group"] == g]
        bp = len({r["bioproject"] for r in rs if r["bioproject"]})
        blank = sum(1 for r in rs if not r["bioproject"])
        bps = f"{bp}" + (f" (and {blank} run{'s' if blank > 1 else ''} with none)" if blank else "")
        lines.append(f"| {g} | {len(rs):,} | {bps} | {'yes' if inside else 'no'} | {why} |")
    survey = [r for r in rows if r["in_survey"] == "yes"]
    lines.append(f"| **Total** | **{len(rows):,}** | | **{len(survey):,}** | |")
    why = Counter(r["why"] for r in rows if r["group"] == "amplicon filed as WGS or RNA-Seq")
    lines += ["", "Amplicons filed as WGS or RNA-Seq, by reason:", ""]
    lines += [f"- {n:,}: {w}" for w, n in sorted(why.items(), key=lambda x: -x[1])]
    hand = Counter((r["group"], r["why"]) for r in rows if r["why"] in {s for _, s in regroup_sources(rows)})
    if hand:
        lines += ["", "Moved to another group by `survey/regroup.tsv` (stage 1c):", ""]
        lines += [f"- {n:,} to **{g}**: {w}" for (g, w), n in sorted(hand.items(), key=lambda x: -x[1])]
    lines += ["", "## Phase 0's outputs and what to fetch", "",
              "| Group | Runs | Reused in full | Mapped only in Phase 0 | To fetch | Gbp to fetch | TB as SRA stores it |",
              "|---|---|---|---|---|---|---|"]
    tot = Counter()
    for g, inside, _ in GROUPS:
        if not inside:
            continue
        rs = [r for r in survey if r["group"] == g]
        c = Counter(r["reuse"] for r in rs)
        fetch = [r for r in rs if r["fetch_spots"]]
        fb, fy = sum(r["fetch_bases"] for r in fetch), sum(r["fetch_bytes"] for r in fetch)
        tot.update({"runs": len(rs), "full": c["full"], "mapping": c["mapping"], "fetch": len(fetch), "bases": fb,
                    "bytes": fy})
        lines.append(f"| {g} | {len(rs):,} | {c['full']} | {c['mapping']} | {len(fetch):,} | {gbp(fb)} | {tb(fy)} |")
    lines.append(f"| **Total** | **{tot['runs']:,}** | **{tot['full']}** | **{tot['mapping']}** | **{tot['fetch']:,}** | "
                 f"**{gbp(tot['bases'])}** | **{tb(tot['bytes'])}** |")
    rad = [r for r in rows if r["group"] == "RAD"]
    capped = sum(round(r["bases"] * min(r["spots"], SHORT_SPOTS) / r["spots"]) for r in rad)
    lines += ["", f"Short-read runs are fetched as their first {SHORT_SPOTS:,} spots, HiFi runs as their first "
              f"{HIFI_READS:,} reads. Runs that Phase 0 mapped only (route none) are fetched again for the route. "
              f"RAD, if it were fetched, would add {gbp(capped)} Gbp.", "",
              "## Order (section 6)", "",
              f"1 to {sum(1 for r in survey if r['group'] != 'RNA, short reads')}: shotgun DNA, then HiFi, by "
              f"BioProject and run.", ""]
    seen, first_rna = [], None
    for r in survey:
        if r["group"] != "RNA, short reads":
            continue
        p = r["bioproject"] or f"no BioProject: {r['study'] or r['run']}"
        if p not in seen:
            seen.append(p)
        first_rna = first_rna or r["order"]
    lines.append(f"{first_rna} to {len(survey)}: RNA, BioProject by BioProject in this order (Python's "
                 f"`random.Random(1).shuffle` of the {len(seen)} sorted BioProjects):")
    lines.append("")
    lines.append(", ".join(seen) + ".")
    return "\n".join(lines) + "\n"


def commit(phase0):
    try:
        return subprocess.run(["git", "-C", str(phase0), "rev-parse", "--short=7", "HEAD"], capture_output=True,
                              text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def main(argv=None):
    here = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--phase0", type=Path, default=here / "phase0", help="Phase 0's repository (the submodule)")
    ap.add_argument("--survey", type=Path, default=here / "survey", help="folder with the hand table regroup.tsv")
    ap.add_argument("--out", type=Path, default=here / "survey", help="folder for runs.tsv and RUNS.md")
    a = ap.parse_args(argv)
    rows = build(a.phase0, a.survey)
    names = [f"inventory/{x}" for x in ("runs_tagged.tsv", "SraRunTable_A.csv", "SraRunTable_B.csv",
                                         "SraRunTable_C.csv")] + [f"{t}/runs.tsv" for t in PHASE0_TESTS]
    inputs = [(n, md5(a.phase0 / n)) for n in names]
    a.out.mkdir(parents=True, exist_ok=True)
    with open(a.out / "runs.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (a.out / "RUNS.md").write_text(summary(rows, a.phase0, inputs))
    n = sum(1 for r in rows if r["in_survey"] == "yes")
    print(f"written {a.out / 'runs.tsv'}: {len(rows):,} runs, {n:,} in the survey; and {a.out / 'RUNS.md'}")
    return rows


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileNotFoundError) as e:
        sys.exit(f"stopped: {e}")
