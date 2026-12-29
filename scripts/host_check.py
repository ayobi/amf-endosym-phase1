"""The host identity check of PROTOCOL.md section 5: does a run's sample really hold an AMF?

A run's eukaryotic SSU pieces, as SSUplex cuts them from its reads, are placed against SILVA 144 with entry
8's VSEARCH command, the same one Phase 0 uses for its route. Each placed piece is labelled from its top
hits, and the run gets one of three verdicts:

  pass        a >= 10 and a >= f / 10
  fail        e >= 100, and a < 10 or a < f / 10
  unchecked   anything else: too little eukaryotic SSU to tell

with a the AMF pieces, f the fungal pieces (AMF included) and e every placed eukaryotic piece. The 10 is the
power rule's and the tenth is E2's and E5's, so the check adds no number of its own.

"Placed" means VSEARCH gave the piece at least one hit at 75% identity or more. A piece under 60 bp is
dropped before placement (entry 10, rule 5). A piece whose top hits are not all in one of these groups is
counted in e alone: it was placed, but it says nothing about the host.

The check never changes a level or a count. What it changes is which unit a run is reported under
(section 5, rule 4), and that is the caller's to apply, not this script's.

Usage, one run at a time, as the per-run steps of section 4.1 would call it:

  python scripts/host_check.py --run SRR1234567 --pieces run.ssuplex.eukaryota.fasta \\
      --silva db/silva/SILVA_144_SSURef_NR99_tax_silva.fasta --taxonomy db/silva/taxonomy.tsv --out work/

and over many runs at once, for stage 1a (section 7), which also scores them against what is expected:

  python scripts/host_check.py --pieces-dir work/pieces --out survey/ --expected survey/expected_hosts.tsv

Each run writes `<out>/host/<run>.json`, which is read again instead of placing the pieces a second time.
The tables are `<out>/host_check.tsv` and `<out>/HOST_CHECK.md`; with --expected the report is the stage 1a
report and says whether the stage passes.
"""
import argparse
import csv
import json
import os
import random
import re
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

__version__ = "0.1"

# entry 8's VSEARCH command, as scripts/rescore_stage0a_m.py sets it in Phase 0
VSEARCH_ARGS = ["--id", "0.75", "--maxaccepts", "0", "--maxrejects", "0", "--top_hits_only",
                "--strand", "both", "--iddef", "0"]
BATCH = 500                 # queries per VSEARCH call, as in Phase 0
MIN_PIECE_BP = 60           # entry 10, rule 5
GENUS_ID = 94.5             # 4.1 (Yarza et al. 2014), only for the genus this script reports
AMF_NAMES = ("Glomeromycota", "Glomeromycotina", "Glomeromycetes")
FUNGI_NAME = "Fungi"
EUKARYOTA_NAME = "Eukaryota"
PASS_PIECES = 10            # the power rule's N >= 10
PASS_SHARE = 10             # E2's and E5's ten-fold
FAIL_PLACED = 100           # below this there is too little eukaryotic SSU to tell
SAMPLE = 3000               # pieces placed in the first pass (section 5, choice 5)
SAMPLE_MARGIN = 2           # how far clear of a threshold an estimate must be to stand on the sample
COLS = ["run", "verdict", "why", "amf", "fungal", "placed", "pieces", "short", "unplaced", "other",
        "amf_genus", "amf_genus_pieces", "top_genus", "top_genus_pieces", "sampled", "of_pieces"]
NOT_A_NAME = re.compile(r"^(uncultured|unidentified|metagenome|environmental|incertae)", re.IGNORECASE)


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_atomic(path, text):
    tmp = Path(str(path) + ".part")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def read_fasta(path):
    """{name: sequence} of a FASTA, the name being its header's first word. Stops on a repeated name."""
    out, name, parts = {}, None, []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(parts)
                name, parts = line[1:].split(None, 1)[0], []
                if name in out:
                    raise ValueError(f"{path}: the piece {name} is in the file twice")
            elif name is not None:
                parts.append(line.strip())
    if name is not None:
        out[name] = "".join(parts)
    return out


# ------------------------------------------------------------------ the rule ---
def piece_label(hits, tax):
    """(group, genus) of one piece from its top hits. hits: [(target, identity)], every equally best one;
    tax: target -> the SILVA path as a list. group is "amf", "fungal", "other" (placed, but its top hits do
    not all agree on Fungi) or "unplaced". genus is the name one level above the organism where every top hit
    shares it, at 94.5% identity or more, and the organism's own name begins with it, which is SILVA's genus
    for an AMF record. It is reported, never used for the verdict, so a name SILVA writes another way is
    left blank rather than guessed."""
    if not hits:
        return "unplaced", None
    paths = [tax[t] for t, _ in hits]
    group = "other"
    if all(any(x in AMF_NAMES for x in p) for p in paths):
        group = "amf"
    elif all(FUNGI_NAME in p for p in paths):
        group = "fungal"
    genus = None
    if max(i for _, i in hits) >= GENUS_ID:
        named = {(p[-2], p[-1]) for p in paths if len(p) > 1}
        if len(named) == 1:
            name, organism = named.pop()
            if name and not NOT_A_NAME.match(name) and organism.split()[:1] == [name]:
                genus = name
    return group, genus


def why_unchecked(row):
    """Why a run came out unchecked, in a few words. Two quite different things are called unchecked and
    the word alone hides which: a run whose pieces are all under the 60 bp floor cannot be checked at all,
    while a run with pieces placed but too few of them has simply shown too little. Worked out from the
    counts the row already holds, so a row written before this column existed can be filled in without
    placing anything again (stage 1a, 2026-12-28)."""
    if row.get("verdict") != "unchecked":
        return ""
    pieces, short = int(row.get("pieces") or 0), int(row.get("short") or 0)
    if pieces == 0 and short > 0:
        return f"no piece reached {MIN_PIECE_BP} bp; the reads are too short to place"
    if pieces == 0:
        return "no eukaryotic SSU pieces at all"
    return f"only {row.get('placed', 0)} pieces placed, under the {FAIL_PLACED} a verdict needs"


def verdict(counts):
    """The run's verdict from its counts, by the rule of section 5."""
    a, f, e = counts["amf"], counts["fungal"], counts["placed"]
    if a >= PASS_PIECES and a * PASS_SHARE >= f:
        return "pass"
    if e >= FAIL_PLACED:
        return "fail"
    return "unchecked"


def sample_of(pieces, run, n):
    """n of a run's pieces, drawn at random but the same every time: the run's own accession is the seed, so
    a rerun places the same pieces and gives the same row. Fewer than n pieces: all of them."""
    names = sorted(pieces)
    if len(names) <= n:
        return pieces
    return {k: pieces[k] for k in random.Random(run).sample(names, n)}


def sample_stands(counts, factor=SAMPLE_MARGIN):
    """Whether a sample settles the verdict: the same verdict when its estimate is `factor` too high and
    `factor` too low. The share test (a * 10 >= f) is a ratio, so scaling cannot move it; what this really
    asks is whether the estimate is clear of the two count thresholds. A run that is not clear is placed in
    full, so sampling never changes a verdict, only how long an easy run takes."""
    lo = {k: v / factor for k, v in counts.items()}
    hi = {k: v * factor for k, v in counts.items()}
    return verdict(lo) == verdict(hi) == verdict(counts)


def score(pieces, hits, tax, labels=None):
    """One run's row of COLS, without its name: the counts, the verdict and the genus to report.
    pieces: {name: sequence}; hits: {name: [(target, identity)]}; tax: {target: path as a list}. With
    labels, {name: (group, genus)} is used instead of hits and tax, which place_labels() works out batch by
    batch so a run's hits are never all in memory at once. A fungal piece counts an AMF piece too, as the
    rule's a >= f / 10 reads."""
    counts = Counter()
    genera, all_genera = Counter(), Counter()
    for name, seq in pieces.items():
        if len(seq) < MIN_PIECE_BP:
            counts["short"] += 1
            continue
        counts["pieces"] += 1
        group, genus = labels.get(name, ("unplaced", None)) if labels is not None \
            else piece_label(hits.get(name, []), tax)
        if group == "unplaced":
            counts["unplaced"] += 1
            continue
        counts["placed"] += 1
        if genus:
            all_genera[genus] += 1
        if group == "amf":
            counts["amf"] += 1
            counts["fungal"] += 1
            if genus:
                genera[genus] += 1
        elif group == "fungal":
            counts["fungal"] += 1
        else:
            counts["other"] += 1
    top, top_any = genera.most_common(1), all_genera.most_common(1)
    row = {k: counts[k] for k in ("amf", "fungal", "placed", "pieces", "short", "unplaced", "other")}
    row["verdict"] = verdict(counts)
    row["amf_genus"] = top[0][0] if top else ""
    row["amf_genus_pieces"] = top[0][1] if top else 0
    row["top_genus"] = top_any[0][0] if top_any else ""
    row["top_genus_pieces"] = top_any[0][1] if top_any else 0
    row["why"] = why_unchecked(row)
    return row


# ------------------------------------------------------------- placement ---
def load_taxonomy(path, targets):
    """{target: the SILVA path as a list} for the targets wanted. Stops if any is not in the file."""
    tax = {}
    with open(path, encoding="ascii", errors="replace") as fh:
        next(fh)
        for line in fh:
            acc, _, path_ = line.rstrip("\n").partition("\t")
            if acc in targets:
                tax[acc] = [x.strip() for x in path_.split(";") if x.strip()]
    missing = targets - tax.keys()
    if missing:
        raise RuntimeError(f"{len(missing)} VSEARCH targets are not in {path}")
    return tax


def place(queries, work, args, log, collect=True):
    """{name: [(target, identity)]} for every query placed, from VSEARCH with entry 8's command, in batches
    of BATCH. A finished batch is kept, so an interrupted run goes on where it stopped. With collect=False
    the hits are not held: the batch files are written and their paths returned, for place_labels()."""
    work.mkdir(parents=True, exist_ok=True)
    names = sorted(queries)
    done = []
    hits = {} if collect else None
    for k in range(0, len(names), BATCH):
        part = names[k:k + BATCH]
        out = work / f"{k // BATCH:05d}.tsv"
        if not out.exists():
            fa = work / f"{k // BATCH:05d}.fasta"
            fa.write_text("".join(f">{n}\n{queries[n]}\n" for n in part))
            tmp = Path(str(out) + ".part")
            cmd = [args.vsearch, "--usearch_global", str(fa), "--db", str(args.silva), *VSEARCH_ARGS,
                   "--userout", str(tmp), "--userfields", "query+target+id",
                   "--threads", str(args.threads), "--quiet"]
            with open(log, "a") as fh:
                fh.write("$ " + " ".join(cmd) + "\n")
                fh.flush()
                p = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT)
            if p.returncode != 0 or not tmp.exists():
                tmp.unlink(missing_ok=True)
                raise RuntimeError(f"VSEARCH failed on batch {k // BATCH} (exit {p.returncode}); see {log}")
            os.replace(tmp, out)
            fa.unlink(missing_ok=True)
        done.append(out)
        if hits is None:
            continue
        for line in open(out):
            q, t, i = line.rstrip("\n").split("\t")
            hits.setdefault(q, []).append((t, float(i)))
    return done if hits is None else hits


def place_labels(queries, work, args, log):
    """{name: (group, genus)} for every query, placed batch by batch. Entry 19's problem, met again in
    Phase 1: VSEARCH keeps every tied top hit and short SSU pieces tie with thousands of SILVA sequences,
    about 10,500 a piece, so holding every hit of a whole run at once is tens of gigabytes and the kernel
    kills it (SRR15311779, 33,691 pieces, 2026-12-17). Only each piece's (group, genus) is needed, so a
    batch is read, labelled and dropped. The hits and the labels are exactly place()'s, batch for batch."""
    files = place(queries, work, args, log, collect=False)
    targets = set()
    for f in files:                                   # the distinct SILVA records, names only
        for line in open(f):
            targets.add(line.split("\t", 2)[1])
    tax = load_taxonomy(args.taxonomy, targets) if targets else {}
    labels, keep = {}, {}
    for f in files:
        batch = {}
        for line in open(f):
            q, t, i = line.rstrip("\n").split("\t")
            batch.setdefault(q, []).append((keep.setdefault(t, t), float(i)))
        for q, hs in batch.items():
            labels[q] = piece_label(hs, tax)
    return labels


def score_labels(pieces, labels):
    """score() from each piece's (group, genus) instead of its hits."""
    return score(pieces, None, None, labels=labels)


def check_run(run, fasta, args):
    """One run's row, placing its pieces unless <out>/host/<run>.json is already there."""
    done = args.out / "host" / f"{run}.json"
    if done.exists():
        row = json.loads(done.read_text())
        for c in COLS:                                # a row written before a column existed
            row.setdefault(c, "")
        if not row["why"]:
            row["why"] = why_unchecked(row)           # from the counts, so nothing is placed again
        return row
    pieces = read_fasta(fasta)
    work = args.out / "host" / "place" / run
    log = args.out / "host" / "vsearch.log"
    n = getattr(args, "sample", None)
    n = SAMPLE if n is None else n                    # --sample 0 places every run in full

    # First pass: a sample. Placing every piece of an RNA run takes hours (SRR15311779: 33,691 pieces,
    # 8,500 s), and the verdict rarely needs them all, so the run is placed in full only where the sample
    # leaves it close to a threshold. Section 5, choice 5.
    taken = sample_of(pieces, run, n) if n else pieces
    labels = place_labels(taken, work / "sample", args, log) if taken else {}
    row = score(taken, None, None, labels=labels)
    row["sampled"], row["of_pieces"] = len(taken), len(pieces)
    if len(taken) < len(pieces):
        scale = len(pieces) / len(taken)
        est = {k: row[k] * scale for k in ("amf", "fungal", "placed")}
        row["verdict"] = verdict(est)
        row["why"] = why_unchecked(row)
        if not sample_stands(est):
            labels = place_labels(pieces, work / "all", args, log)
            row = score(pieces, None, None, labels=labels)
            row["sampled"], row["of_pieces"] = len(pieces), len(pieces)
    row = {"run": run, **row}
    done.parent.mkdir(parents=True, exist_ok=True)
    write_atomic(done, json.dumps(row, indent=1) + "\n")
    if not getattr(args, "keep_batches", False):
        # A run's batch files are its hits on disk: 1.2 GB a batch, measured, so 82 GB for a run of 33,691
        # pieces placed in full. They exist so an interrupted placement resumes; once the row is written
        # they are spent, and 616 RNA runs of them would fill the disk many times over. The row itself is
        # what resumes the run (the <run>.json above).
        shutil.rmtree(work, ignore_errors=True)
    return row


# ---------------------------------------------------------------- reports ---
def silva_names(taxonomy):
    """How many SILVA records carry each of the three AMF names, and which genera they hold: the check's
    own ground, counted so that a SILVA file without AMF cannot pass unnoticed (stage 1a)."""
    found, genera = Counter(), Counter()
    with open(taxonomy, encoding="ascii", errors="replace") as fh:
        next(fh)
        for line in fh:
            _, _, path_ = line.rstrip("\n").partition("\t")
            parts = [x.strip() for x in path_.split(";") if x.strip()]
            hit = [n for n in AMF_NAMES if n in parts]
            if hit:
                for n in hit:
                    found[n] += 1
                if len(parts) > 1 and parts[-1].split()[:1] == [parts[-2]]:
                    genera[parts[-2]] += 1
    return found, genera


def report(rows, expected, names, genera, inputs):
    """HOST_CHECK.md; with expected, the stage 1a report."""
    by = {r["run"]: r for r in rows}
    out = ["# Host identity check" + (" — stage 1a" if expected else ""), "",
           f"`scripts/host_check.py` v{__version__}, the rule of PROTOCOL.md section 5, on {len(rows)} runs.",
           "", "## Verdicts", "", "| Verdict | Runs |", "|---|---:|"]
    counts = Counter(r["verdict"] for r in rows)
    for v in ("pass", "fail", "unchecked"):
        out.append(f"| {v} | {counts[v]:,} |")
    why = Counter(r["why"] for r in rows if r["verdict"] == "unchecked" and r.get("why"))
    if why:
        out += ["", "Unchecked is not one thing. A run whose pieces are all under the "
                f"{MIN_PIECE_BP} bp floor cannot be checked at all; one with pieces placed but too few of "
                "them has shown too little.", "", "| Why unchecked | Runs |", "|---|---:|"]
        for reason, k in why.most_common():
            out.append(f"| {reason} | {k:,} |")
    out += ["", "## The AMF names in SILVA", "",
            "The check rests on these names being in the SILVA file it searches.", "",
            "| Name | Records |", "|---|---:|"]
    for n in AMF_NAMES:
        out.append(f"| {n} | {names[n]:,} |")
    want = ("Gigaspora", "Rhizophagus", "Diversispora")
    out += ["", "Genera of Phase 0's AMF hosts, among those records: "
            + ", ".join(f"{g} ({genera[g]:,})" for g in want) + ".", ""]
    if expected:
        out += ["## Against what was expected", "",
                "Stage 1a passes if every expected-pass run passes or is unchecked, and no expected-fail run"
                " passes (PROTOCOL.md section 7).", "", "| Run | Expected | Verdict | AMF | Fungal | Placed | OK |",
                "|---|---|---|---:|---:|---:|---|"]
        ok_all = True
        for e in expected:
            r = by.get(e["run"])
            if r is None:
                out.append(f"| {e['run']} | {e['expect']} | not run | | | | no |")
                ok_all = False
                continue
            ok = {"pass": r["verdict"] in ("pass", "unchecked"),
                  "fail": r["verdict"] != "pass",
                  "few": r["verdict"] == "unchecked" and r["placed"] < FAIL_PLACED}[e["expect"]]
            ok_all = ok_all and ok
            out.append(f"| {r['run']} | {e['expect']} | {r['verdict']} | {r['amf']:,} | {r['fungal']:,} | "
                       f"{r['placed']:,} | {'yes' if ok else '**no**'} |")
        out += ["", f"**Stage 1a {'passes' if ok_all else 'does not pass'}.**", ""]
    out += ["## Every run", "", "| " + " | ".join(COLS) + " |",
            "|" + "---|" * len(COLS)]
    for r in sorted(rows, key=lambda r: r["run"]):
        out.append("| " + " | ".join(f"{r[c]:,}" if isinstance(r.get(c), int) else str(r.get(c, ""))
                                     for c in COLS) + " |")
    out += ["", "## Inputs", ""] + [f"- `{x}`" for x in inputs] + [""]
    return "\n".join(out)


def main(argv=None):
    here = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", help="one run's accession, with --pieces")
    ap.add_argument("--pieces", type=Path, help="that run's SSUplex eukaryota FASTA")
    ap.add_argument("--pieces-dir", type=Path, help="a folder of <run>.ssuplex.eukaryota.fasta, for many runs")
    ap.add_argument("--expected", type=Path, help="survey/expected_hosts.tsv: scores the runs for stage 1a")
    ap.add_argument("--silva", type=Path, help="the SILVA 144 FASTA, as Phase 0's db/silva/manifest.json names it")
    ap.add_argument("--taxonomy", type=Path, help="its taxonomy.tsv")
    ap.add_argument("--vsearch", default="vsearch")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--out", type=Path, default=here / "survey", help="folder for host/, host_check.tsv and HOST_CHECK.md")
    a = ap.parse_args(argv)
    if bool(a.run) != bool(a.pieces) or bool(a.run) == bool(a.pieces_dir):
        ap.error("give either --run with --pieces, or --pieces-dir")
    if not a.silva or not a.taxonomy:
        ap.error("--silva and --taxonomy are needed")
    jobs = ([(a.run, a.pieces)] if a.run else
            sorted((p.name.split(".")[0], p) for p in a.pieces_dir.glob("*.fasta")))
    if not jobs:
        ap.error(f"no .fasta files in {a.pieces_dir}")
    (a.out / "host").mkdir(parents=True, exist_ok=True)
    rows, t0 = [], time.time()
    for run, fasta in jobs:
        rows.append(check_run(run, fasta, a))
        print(f"  {run}: {rows[-1]['verdict']} "
              f"(a {rows[-1]['amf']}, f {rows[-1]['fungal']}, e {rows[-1]['placed']})", flush=True)
    rows.sort(key=lambda r: r["run"])
    with open(a.out / "host_check.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    names, genera = silva_names(a.taxonomy)
    expected = read_tsv(a.expected) if a.expected else None
    inputs = [str(a.silva), str(a.taxonomy)] + ([str(a.expected)] if a.expected else [])
    write_atomic(a.out / "HOST_CHECK.md", report(rows, expected, names, genera, inputs))
    print(f"{len(rows)} runs in {time.time() - t0:.0f}s -> {a.out / 'host_check.tsv'} and "
          f"{a.out / 'HOST_CHECK.md'}")
    return rows


if __name__ == "__main__":
    main()
