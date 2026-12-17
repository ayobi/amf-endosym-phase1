#!/usr/bin/env python3
"""Give each survey run its unit, isolate, line, lab, year and RNA prep (Phase 1 PROTOCOL.md 2.2 and 2.3).

Reads survey/runs.tsv (the survey's runs, from make_survey_runs.py), Phase 0's inventory and run tables in the
submodule phase0/, Phase 0's run lists (t1/, t2/, t3/ runs.tsv), and three hand-made tables:
  survey/labs.tsv       SRA center name -> lab, with a source (one lab per research group)
  survey/synonyms.tsv   isolate names that are one isolate, within a genus, with a source
  survey/overrides.tsv  corrections by BioProject, BioSample or run (fields isolate, line, lab or prep), with a
                        reason; a line value may be {sample_prefix} (the sample name before its first
                        underscore) or {biosample} (the BioSample accession)
  survey/lines.tsv      a name that is a line of another isolate, within a genus, with a source: the name is
                        replaced by that isolate and line (Sc2a -> isolate Sc2, line a), so the two share an
                        isolate for E5 but stay separate units and get their own calls
  survey/isolates.tsv   isolates that stage 1c confirmed are one culture shared between labs, with a source

Rules (PROTOCOL.md 2.2):
  Phase 0's runs   keep Phase 0's unit, isolate grouping, lab and RNA prep. Phase 0's units that are not one
                   line of a fungal culture (the BEG34 runs whose line is not stated, and T3's two outside
                   sets) take no new runs; the others take the survey's runs of the same isolate and line.
  isolate          an override; else the inventory's isolate_hint; else the strain part of the organism name
                   ("Glomus sp. acp3" -> acp3). Words of the organism's name and a leading "isolate" are taken
                   off; a name that describes a sample rather than a culture ("soil fungi", "multiple set 1",
                   "peptide treated") means no isolate. Names match after removing spaces, hyphens,
                   underscores, dots and case, within one genus only, and through survey/synonyms.tsv and the
                   "A=B" form of NCBI organism names.
  line             an override; else B+ or B- from the inventory's pair_hint; else survey/lines.tsv; else none.
  no isolate       the run's BioSample is its unit, and its isolate is "none" (not a fungal isolate for E5).
  lab              Phase 0's for its runs; else an override; else survey/labs.tsv; else the SRA center name.
                   GEO submissions get "GEO <BioProject>" and a flag, until their lab is looked up.
  year             the first year in the BioSample's Collection_Date; blank if there is none (entry 9: a
                   missing date counts as the same year).
  prep             DNA runs: dna. RNA runs: Phase 0's for its runs; else an override; else from SRA's
                   LibrarySelection: PolyA or Oligo-dT -> poly-A, Inverse rRNA (rRNA removed) -> total RNA,
                   anything else -> unstated, which counts as poly-A (entry 9).

Writes survey/units.tsv (one row per survey run, in the order of runs.tsv) and survey/UNITS.md (the units, the
labs, isolates seen in more than one lab, and every flag still to decide before the lock). Stops, writing
nothing, on a survey run with no unit, an override of a Phase 0 run, an unknown override field, a Phase 0 unit
it does not know, or a Phase 0 year that the run tables contradict. Needs only Python.

Usage:
  python scripts/make_units.py [--phase0 phase0] [--survey survey]
"""

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

__version__ = "0.2"

# Phase 0's units of inventory runs: genus, isolate, line, and whether survey runs may join them
PHASE0_UNITS = {
    "BEG34 B+": ("Gigaspora", "BEG34", "B+", True),
    "BEG34 B-": ("Gigaspora", "BEG34", "B-", True),
    "BEG34 HiFi": ("Gigaspora", "BEG34", "not stated (HiFi run)", False),
    "BEG34 JGI MT": ("Gigaspora", "BEG34", "not stated (JGI MT runs)", False),
    "BEG34 JGI EM": ("Gigaspora", "BEG34", "not stated (JGI EM runs)", False),
    "D. epigaea S1": ("Diversispora", "S1", "", True),
    "R. irregularis A2": ("Rhizophagus", "A2", "", True),
    "Rhizophagus sp. LPA8": ("Rhizophagus", "LPA8", "", True),
    "MUCL 43194 hyphosphere": ("Rhizophagus", "MUCL 43194", "hyphosphere set (T3)", False),
    "MUCL 43194 added bacterium": ("Rhizophagus", "MUCL 43194", "added-bacterium set (T3)", False),
    **{f"R. irregularis {x}": ("Rhizophagus", x, "", True)
       for x in ("4401", "A1", "A4", "A5", "B3", "C2", "DAOM 197198", "G1", "SL1")},
}
PHASE0_TESTS = ["t1", "t2", "t3"]
KIND = {"shotgun DNA, short reads": ("DNA", "short", "ssu+singlem"), "HiFi": ("DNA", "hifi", "none"),
        "RNA, short reads": ("RNA", "short", "ssu")}
NOT_A_CULTURE = re.compile(r"fung|multiple|treat|microb|mycorrhiza|communit|metagenom|bacteri", re.I)
NO_GENUS = {"uncultured", "fungus", "Glomeromycota", "Glomeromycotina", "Glomeromycetes", "Glomeraceae",
            "Ambisporaceae", "Candidatus"}
PREP_FROM_SELECTION = {"PolyA": "poly-A", "Oligo-dT": "poly-A", "Inverse rRNA": "total RNA"}
OVERRIDE_FIELDS = {"isolate", "line", "lab", "prep"}
PREPS = {"dna", "poly-A", "total RNA", "unstated"}
PAIR_LINE = {"b+": "B+", "bplus": "B+", "wild type": "B+", "b-": "B-", "bminus": "B-", "cured": "B-"}

COLS = ["order", "run", "unit", "isolate", "line", "genus", "organism", "kind", "platform", "prep", "layout",
        "bioproject", "biosample", "year", "lab", "route", "phase0_unit", "isolate_from", "lab_from", "year_from",
        "prep_from", "flags"]


def key(name):
    """An isolate name for matching: no spaces, hyphens, underscores or dots, upper case."""
    return re.sub(r"[\s\-_.]", "", name).upper()


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def genus_of(organism):
    first = organism.split()[0] if organism.strip() else ""
    return "" if first in NO_GENUS else first


def strain_part(organism):
    """The strain in an organism name: 'Glomus sp. acp3' -> 'acp3', 'Rhizophagus cf. irregularis MUCL 46240' ->
    'MUCL 46240'; '' if the name is a binomial or less."""
    words = organism.split()
    if not words or words[0] in NO_GENUS:
        return ""
    rest = words[1:]
    if rest and rest[0] in ("cf.", "aff."):
        rest = rest[1:]
    if rest and (rest[0] == "sp." or re.fullmatch(r"[a-z]+", rest[0])):  # 'sp.' or a species epithet
        rest = rest[1:]
    return " ".join(rest)


def fill(value, t):
    """An override value, with {sample_prefix} and {biosample} filled in from the run's table row."""
    return value.replace("{sample_prefix}", t["Sample Name"].split("_")[0]).replace("{biosample}", t["BioSample"])


def clean_isolate(raw, organism):
    """(display name, [other names it is the same as]) from a raw isolate name; ('', []) when there is none."""
    s = raw.strip()
    words = organism.split()
    for n in (3, 2):  # 'Rhizophagus irregularis MUCL 43194' -> 'MUCL 43194'
        head = " ".join(words[:n])
        if n <= len(words) and s.lower().startswith(head.lower() + " "):
            s = s[len(head):].strip()
            break
    s = re.sub(r"^isolate\s+", "", s, flags=re.I)
    if not s or NOT_A_CULTURE.search(s) or s.lower() in ("missing", "not applicable", "na", "unknown"):
        return "", []
    parts = [p.strip() for p in s.split("=") if p.strip()]
    return parts[0], parts[1:]


def short_organism(organism):
    words = organism.split()
    if len(words) >= 2 and words[1].islower() and words[1] not in ("sp.", "cf."):
        return f"{words[0][0]}. {words[1]}"
    return f"{words[0]} sp." if words else "unknown"


class Synonyms:
    """Isolate names that are one isolate, within a genus (union-find). The name of a Phase 0 isolate wins."""

    def __init__(self, preferred):
        self.parent, self.preferred = {}, preferred

    def find(self, k):
        self.parent.setdefault(k, k)
        while self.parent[k] != k:
            self.parent[k] = self.parent[self.parent[k]]
            k = self.parent[k]
        return k

    def join(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return
        if rb in self.preferred and ra not in self.preferred:
            ra, rb = rb, ra
        elif ra not in self.preferred and rb not in self.preferred and rb < ra:
            ra, rb = rb, ra
        self.parent[rb] = ra


def build(phase0, survey):
    runs = [r for r in read_tsv(survey / "runs.tsv") if r["in_survey"] == "yes"]
    ids = {r["run"] for r in runs}
    inv = {r["run"]: r for r in read_tsv(phase0 / "inventory" / "runs_tagged.tsv") if r["run"] in ids}
    tab = {}
    for f in ("A", "B", "C"):
        with open(phase0 / "inventory" / f"SraRunTable_{f}.csv", newline="") as fh:
            for r in csv.DictReader(fh):
                if r["Run"] in ids:
                    tab.setdefault(r["Run"], r)
    p0 = {}
    for t in PHASE0_TESTS:
        for r in read_tsv(phase0 / t / "runs.tsv"):
            if r["run"] in ids:
                p0.setdefault(r["run"], dict(r, test=t))
    labs = {r["center"]: (r["lab"], r["source"]) for r in read_tsv(survey / "labs.tsv")}
    over = defaultdict(dict)
    for r in read_tsv(survey / "overrides.tsv"):
        if r["field"] not in OVERRIDE_FIELDS:
            raise ValueError(f"overrides.tsv: unknown field {r['field']!r} for {r['accession']}")
        if not r["reason"].strip():
            raise ValueError(f"overrides.tsv: {r['accession']} {r['field']} has no reason")
        over[r["accession"]][r["field"]] = (r["value"], r["reason"])
    for run in ids:
        if run not in tab:
            raise ValueError(f"{run}: not in the SRA run tables")

    # Phase 0's units
    preferred, display = {}, {}
    for unit, (genus, iso, line, _) in PHASE0_UNITS.items():
        preferred[(genus, key(iso))] = iso
        display[(genus, key(iso))] = iso  # a Phase 0 isolate keeps Phase 0's spelling
    syn = {}  # genus -> Synonyms
    def syn_of(genus):
        return syn.setdefault(genus, Synonyms({k for g, k in preferred if g == genus}))
    for r in read_tsv(survey / "synonyms.tsv"):
        syn_of(r["genus"]).join(key(r["same_as"]), key(r["name"]))
    sub = {}  # (genus, key of the name) -> (isolate, line, source), from lines.tsv
    for r in read_tsv(survey / "lines.tsv"):
        if not r["source"].strip():
            raise ValueError(f"lines.tsv: {r['name']} has no source")
        if not r["line"].strip():
            raise ValueError(f"lines.tsv: {r['name']} has no line")
        sub[(r["genus"], key(r["name"]))] = (r["isolate"], r["line"], r["source"])
    shared = {}  # (genus, key of the isolate) -> source, from isolates.tsv
    for r in read_tsv(survey / "isolates.tsv"):
        if not r["source"].strip():
            raise ValueError(f"isolates.tsv: {r['isolate']} has no source")
        shared[(r["genus"], key(r["isolate"]))] = r["source"]

    rows = []
    for r in runs:
        run, t = r["run"], tab[r["run"]]
        organism = t["Organism"]
        kind, platform, route = KIND[r["group"]]
        row = {"order": r["order"], "run": run, "organism": organism, "kind": kind, "platform": platform,
               "route": route, "layout": t.get("LibraryLayout", ""), "bioproject": r["bioproject"],
               "biosample": t["BioSample"], "phase0_unit": "", "flags": []}
        m = re.search(r"\b(19|20)\d\d\b", t.get("Collection_Date", ""))
        row["year"], row["year_from"] = (m.group(0), "Collection_Date") if m else ("", "no date")
        acc_over = {}
        for acc in (r["bioproject"], t["BioSample"], run):
            acc_over.update(over.get(acc, {}))
        if run in p0:
            x = p0[run]
            if acc_over:
                raise ValueError(f"{run}: overrides.tsv may not change a Phase 0 run ({x['test']})")
            if x["unit"] not in PHASE0_UNITS:
                raise ValueError(f"{run}: Phase 0's unit {x['unit']!r} is not in PHASE0_UNITS")
            if x["year"] and x["year"] != row["year"]:
                raise ValueError(f"{run}: Phase 0's year {x['year']} but the run tables give {row['year'] or 'none'}")
            if (x["kind"], x["platform"]) != (kind, platform):
                raise ValueError(f"{run}: Phase 0 has it as {x['kind']} {x['platform']}, the survey as {kind} {platform}")
            genus, iso, line, _ = PHASE0_UNITS[x["unit"]]
            row.update(genus=genus, line=line, lab=x["lab"], prep=x["prep"], phase0_unit=x["unit"], unit=x["unit"],
                       isolate_from=f"Phase 0 {x['test']}", lab_from=f"Phase 0 {x['test']}",
                       prep_from=f"Phase 0 {x['test']}")
            row["_key"] = (genus, key(iso))
            display.setdefault(row["_key"], iso)
            rows.append(row)
            continue
        genus = genus_of(organism)
        # isolate
        hint = inv[run]["isolate_hint"] if run in inv else ""
        if "isolate" in acc_over:
            value, reason = acc_over["isolate"]
            raw, src = ("" if value == "none" else fill(value, t)), f"override: {reason}"
        elif hint:
            raw, src = hint, "inventory isolate_hint"
        else:
            raw, src = strain_part(organism), "organism name"
        name, same = clean_isolate(raw, organism)
        sub_line = ""
        if name and (genus, key(name)) in sub:
            parent, sub_line, why = sub[(genus, key(name))]
            src += f"; {name} is the {sub_line} line of {parent} (lines.tsv: {why})"
            name = parent
        named_as = [x.strip() for x in strain_part(organism).split("=") if x.strip()]
        if name and len(named_as) > 1 and key(name) in {key(x) for x in named_as}:
            same = same + named_as  # the organism's 'A=B' name joins the isolate's other names
        if name and genus:
            for other in same:
                syn_of(genus).join(key(name), key(other))
            row["_key"] = (genus, key(name))
            display.setdefault(row["_key"], name)
        else:
            row["_key"] = None
            if raw and not name:
                src += f" ({raw!r} names a sample, not a culture)"
        row["isolate_from"] = src
        # line
        if "line" in acc_over:
            line = fill(acc_over["line"][0], t)
        else:
            hints = [h.strip().lower() for h in (inv[run]["pair_hint"] if run in inv else "").split(";") if h.strip()]
            lines = {PAIR_LINE[h] for h in hints if h in PAIR_LINE}
            line = lines.pop() if len(lines) == 1 else sub_line
        row.update(genus=genus, line=line)
        # lab
        center = t["Center Name"]
        if "lab" in acc_over:
            row["lab"], row["lab_from"] = acc_over["lab"][0], f"override: {acc_over['lab'][1]}"
        elif center == "GEO":
            row["lab"], row["lab_from"] = f"GEO {r['bioproject']}", "GEO submission"
            row["flags"].append("lab: GEO submission, its lab not looked up yet")
        elif center in labs:
            row["lab"], row["lab_from"] = labs[center][0], f"labs.tsv: {labs[center][1]}"
        else:
            row["lab"], row["lab_from"] = center, "SRA center name"
        # prep
        if kind == "DNA":
            row["prep"], row["prep_from"] = "dna", "DNA run"
        elif "prep" in acc_over:
            row["prep"], row["prep_from"] = acc_over["prep"][0], f"override: {acc_over['prep'][1]}"
        else:
            sel = t.get("LibrarySelection", "")
            row["prep"] = PREP_FROM_SELECTION.get(sel, "unstated")
            row["prep_from"] = f"SRA LibrarySelection {sel or '(blank)'}"
        if row["prep"] not in PREPS:
            raise ValueError(f"{run}: prep {row['prep']!r} is not one of {sorted(PREPS)}")
        rows.append(row)

    # canonical isolates, units
    def canon(k):
        genus, name = k
        return (genus, syn_of(genus).find(name))

    open_units = {}
    for unit, (genus, iso, line, can_join) in PHASE0_UNITS.items():
        if can_join:
            open_units[(canon((genus, key(iso))), line)] = unit
    names = {}
    for row in rows:
        k = row.pop("_key")
        if k is None:
            row["isolate"], row["unit"] = "none", f"{row['biosample']} ({row['organism']})"
            row["flags"].append("no isolate name: its BioSample is its unit")
            continue
        c = canon(k)
        shown = display.get(c) or display[k]
        row["isolate"] = f"{c[0]} {shown}"
        if row["phase0_unit"]:
            continue
        unit = open_units.get((c, row["line"]))
        if unit is None:
            unit = names.setdefault((c, row["line"]), f"{short_organism(row['organism'])} {shown}"
                                    + (f" {row['line']}" if row["line"] else ""))
        row["unit"] = unit
        if k != c:
            row["isolate_from"] += f"; same isolate as {display.get(c, c[1])} (synonyms)"
    # isolates seen in more than one lab, and a possible synonym nobody has sourced
    labs_of = defaultdict(set)
    for row in rows:
        if row["isolate"] != "none":
            labs_of[row["isolate"]].add(row["lab"])
    named = {}
    for row in rows:
        if row["isolate"] != "none":
            genus, shown = row["isolate"].split(" ", 1)
            named[(genus, key(shown))] = row["isolate"]
    for row in rows:
        if row["isolate"] == "none":
            continue
        genus, shown = row["isolate"].split(" ", 1)
        if len(labs_of.get(row["isolate"], ())) > 1:
            row["flags"].append("one isolate shared between labs (isolates.tsv)" if (genus, key(shown)) in shared
                                else "isolate seen in more than one lab: check that it is one isolate")
        k = key(shown)
        base = named.get((genus, k[:-1])) if k[-1:].isalpha() and len(k) > 2 else None
        if base:
            row["flags"].append(f"named as {base} plus one letter: may be a line of it, or the same isolate; "
                                "no source says so, so they are kept apart")
    # checks
    unit_key = {}
    for row in rows:
        k = (row["isolate"], row["line"]) if row["isolate"] != "none" else (row["biosample"],)
        if unit_key.setdefault(row["unit"], k) != k:
            raise ValueError(f"unit {row['unit']!r} holds two isolates or lines: {unit_key[row['unit']]} and {k}")
    for row in rows:
        row["flags"] = " | ".join(row["flags"])
    if len(rows) != len(runs):
        raise ValueError("a survey run has no row")
    return rows


def summary(rows):
    units = defaultdict(list)
    for r in rows:
        units[r["unit"]].append(r)
    named = {u for u, rs in units.items() if rs[0]["isolate"] != "none"}
    lines = ["# The survey's units", "",
             f"Made by `scripts/make_units.py` v{__version__} from `survey/runs.tsv`, Phase 0's inventory and run "
             "lists, and the hand tables `survey/labs.tsv`, `survey/synonyms.tsv` and `survey/overrides.tsv`. "
             "Rules: PROTOCOL.md 2.2 and 2.3.", "",
             "## Counts", "",
             f"- Runs: {len(rows):,}, in {len(units):,} units.",
             f"- Units of a named isolate or line: {len(named):,} "
             f"({sum(len(units[u]) for u in named):,} runs, {len({units[u][0]['isolate'] for u in named}):,} "
             "isolates).",
             f"- Units that are one BioSample (no isolate name): {len(units) - len(named):,} "
             f"({sum(len(rs) for u, rs in units.items() if u not in named):,} runs).",
             f"- Phase 0's units: {len({r['phase0_unit'] for r in rows if r['phase0_unit']})}, holding "
             f"{sum(1 for r in rows if r['phase0_unit']):,} Phase 0 runs and "
             f"{sum(1 for r in rows if not r['phase0_unit'] and r['unit'] in PHASE0_UNITS):,} survey runs that joined them.",
             f"- RNA prep: " + ", ".join(f"{p} {n:,}" for p, n in Counter(r["prep"] for r in rows if r["kind"] == "RNA")
                                         .most_common()) + ".", "",
             "## Units of a named isolate or line", "",
             "| Unit | Isolate | Line | Runs (DNA, RNA) | BioProjects | Labs | Years |", "|---|---|---|---|---|---|---|"]
    for u in sorted(named, key=lambda u: (-len(units[u]), u)):
        rs = units[u]
        k = Counter(r["kind"] for r in rs)
        lines.append(f"| {u} | {rs[0]['isolate']} | {rs[0]['line']} | {len(rs)} ({k['DNA']}, {k['RNA']}) | "
                     f"{len({r['bioproject'] for r in rs})} | {', '.join(sorted({r['lab'] for r in rs}))} | "
                     f"{', '.join(sorted({r['year'] for r in rs if r['year']})) or '-'} |")
    lines += ["", "## Labs", "", "| Lab | Runs | Named isolates | Units of one BioSample |", "|---|---|---|---|"]
    by_lab = defaultdict(list)
    for r in rows:
        by_lab[r["lab"]].append(r)
    for lab in sorted(by_lab, key=lambda x: (-len(by_lab[x]), x)):
        rs = by_lab[lab]
        iso = sorted({r["isolate"] for r in rs if r["isolate"] != "none"})
        lines.append(f"| {lab} | {len(rs)} | {len(iso)} | {len({r['unit'] for r in rs if r['isolate'] == 'none'})} |")
    labs_of = defaultdict(set)
    for r in rows:
        if r["isolate"] != "none":
            labs_of[r["isolate"]].add(r["lab"])
    lines += ["", "## Isolates seen in more than one lab", "",
              "Matched by name within a genus (PROTOCOL.md 2.2). Each should be one isolate, shared between labs.", "",
              "| Isolate | Labs |", "|---|---|"]
    for iso in sorted(labs_of, key=lambda i: (-len(labs_of[i]), i)):
        if len(labs_of[iso]) > 1:
            lines.append(f"| {iso} | {', '.join(sorted(labs_of[iso]))} |")
    flags = defaultdict(lambda: defaultdict(list))
    for r in rows:
        for f in filter(None, r["flags"].split(" | ")):
            flags[f][r["bioproject"] or "(no BioProject)"].append(r["run"])
    open_flags = [f for f in flags if "check" in f or "not looked up" in f]
    for head, which in (("## Settled in stage 1c", [f for f in flags if f not in open_flags]),
                        ("## Still to decide or check before the lock", open_flags)):
        lines += ["", head, ""]
        if not which:
            lines.append("Nothing.")
        for f in sorted(which, key=lambda f: (f.startswith("no isolate"), f)):
            projects = flags[f]
            n = sum(len(v) for v in projects.values())
            lines.append(f"- **{f}**: {n} runs in "
                         + ", ".join(f"{p} ({len(v)})" for p, v in sorted(projects.items())))
    lines += ["", "The sources of every decision are in `survey/DECISIONS.md` and in the hand tables themselves."]
    return "\n".join(lines) + "\n"


def main(argv=None):
    here = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--phase0", type=Path, default=here / "phase0", help="Phase 0's repository (the submodule)")
    ap.add_argument("--survey", type=Path, default=here / "survey", help="folder with runs.tsv and the hand tables")
    a = ap.parse_args(argv)
    rows = build(a.phase0, a.survey)
    with open(a.survey / "units.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (a.survey / "UNITS.md").write_text(summary(rows))
    print(f"written {a.survey / 'units.tsv'}: {len(rows):,} runs in {len({r['unit'] for r in rows}):,} units; "
          f"and {a.survey / 'UNITS.md'}")
    return rows


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileNotFoundError) as e:
        sys.exit(f"stopped: {e}")
