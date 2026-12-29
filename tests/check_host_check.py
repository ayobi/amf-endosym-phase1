"""Checks scripts/host_check.py v0.1 against PROTOCOL.md section 5 and stage 1a (section 7).

Part 1, on made-up pieces and a made-up SILVA taxonomy, checks every branch of the rule: what makes a piece
AMF, fungal, other or unplaced; the three verdicts and each edge of their thresholds; the 60 bp floor; the
genus the script reports; the SILVA name count; and the stage 1a scoring, including a run that was not run.
Part 2 checks the committed survey/expected_hosts.tsv against Phase 0's own run tables, so the list stage 1a
scores cannot drift from the runs Phase 0 used.

VSEARCH is never called: placement is passed in, as the script takes it. Run it from anywhere:

  python tests/check_host_check.py
"""
import csv
import json
import importlib.util
import io
import contextlib
import shutil
import sys
import tempfile
import threading
import time
import types
from pathlib import Path

root = Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location("host_check", root / "scripts" / "host_check.py")
H = importlib.util.module_from_spec(spec)
spec.loader.exec_module(H)

fails = []


def check(ok, what):
    if not ok:
        fails.append(what)


def tsv(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


# =================================================================== part 1 ===
check(H.__version__ == "0.1", "host_check.py is v0.1")

# a made-up SILVA: an AMF record, two other fungi, a plant, a bacterium, and an AMF record SILVA names oddly
TAX = {
    "AMF1": ["Eukaryota", "Opisthokonta", "Fungi", "Mucoromycota", "Glomeromycotina", "Glomeromycetes",
             "Glomerales", "Glomeraceae", "Rhizophagus", "Rhizophagus irregularis"],
    "AMF2": ["Eukaryota", "Opisthokonta", "Fungi", "Mucoromycota", "Glomeromycotina", "Glomeromycetes",
             "Diversisporales", "Gigasporaceae", "Gigaspora", "Gigaspora margarita"],
    "AMF3": ["Eukaryota", "Opisthokonta", "Fungi", "Glomeromycota", "Glomeromycetes", "Glomerales",
             "Glomeraceae", "Glomus", "uncultured Glomus sp."],
    "FUN1": ["Eukaryota", "Opisthokonta", "Fungi", "Ascomycota", "Sordariomycetes", "Hypocreales",
             "Nectriaceae", "Fusarium", "Fusarium oxysporum"],
    "FUN2": ["Eukaryota", "Opisthokonta", "Fungi", "Mortierellomycota", "Mortierellomycetes",
             "Mortierellales", "Mortierellaceae", "Linnemannia", "Linnemannia elongata"],
    "PLANT": ["Eukaryota", "Archaeplastida", "Chloroplastida", "Charophyta", "Phragmoplastophyta",
              "Streptophyta", "Embryophyta", "Lotus", "Lotus japonicus"],
    "BACT": ["Bacteria", "Proteobacteria", "Gammaproteobacteria", "Pseudomonadales", "Pseudomonadaceae",
             "Pseudomonas", "Pseudomonas fluorescens"],
}


def label(targets, identity=99.0):
    return H.piece_label([(t, identity) for t in targets], TAX)


check(label(["AMF1"]) == ("amf", "Rhizophagus"), "one AMF hit: amf, with its genus")
check(label(["AMF1", "AMF2"])[0] == "amf", "two AMF hits in different genera are still amf")
check(label(["AMF1", "AMF2"])[1] is None, "two genera: no genus reported")
check(label(["AMF3"]) == ("amf", None),
      "an AMF record whose organism does not begin with the genus: amf, but no genus guessed")
check(label(["FUN1"]) == ("fungal", "Fusarium"), "a non-AMF fungus: fungal")
check(label(["AMF1", "FUN1"])[0] == "fungal", "AMF and non-AMF fungal hits together: fungal, not amf")
check(label(["PLANT"])[0] == "other", "a plant: other")
check(label(["BACT"])[0] == "other", "a bacterium: other")
check(label(["FUN1", "PLANT"])[0] == "other", "fungal and plant hits together: other")
check(label([])[0] == "unplaced", "no hit: unplaced")
check(label(["AMF1"], identity=94.4)[1] is None, "below 94.5% identity no genus is reported")
check(label(["AMF1"], identity=94.5) == ("amf", "Rhizophagus"), "at 94.5% the genus is reported")
check(label(["AMF1"], identity=94.4)[0] == "amf", "identity never changes the group, only the genus")


def run_score(spec, length=120):
    """spec: {piece name: [targets]}; a None value is a piece VSEARCH did not place."""
    pieces = {n: "A" * length for n in spec}
    hits = {n: [(t, 99.0) for t in v] for n, v in spec.items() if v}
    return H.score(pieces, hits, TAX)


# the three verdicts, at each edge
r = run_score({f"p{i}": ["AMF1"] for i in range(10)})
check(r["verdict"] == "pass" and r["amf"] == 10, "10 AMF pieces and nothing else: pass")
check(run_score({f"p{i}": ["AMF1"] for i in range(9)})["verdict"] == "unchecked",
      "9 AMF pieces: not enough to pass, and too few placed to fail")
r = run_score({**{f"a{i}": ["AMF1"] for i in range(10)}, **{f"f{i}": ["FUN1"] for i in range(90)}})
check(r["fungal"] == 100 and r["verdict"] == "pass", "a = 10 and f = 100: a >= f/10, so pass")
r = run_score({**{f"a{i}": ["AMF1"] for i in range(10)}, **{f"f{i}": ["FUN1"] for i in range(91)}})
check(r["fungal"] == 101 and r["verdict"] == "fail", "a = 10 and f = 101: a < f/10, and e >= 100, so fail")
r = run_score({**{f"a{i}": ["AMF1"] for i in range(9)}, **{f"f{i}": ["FUN1"] for i in range(91)}})
check(r["placed"] == 100 and r["verdict"] == "fail", "e = 100 exactly, with too few AMF: fail")
r = run_score({**{f"a{i}": ["AMF1"] for i in range(9)}, **{f"f{i}": ["FUN1"] for i in range(90)}})
check(r["placed"] == 99 and r["verdict"] == "unchecked", "e = 99: unchecked, whatever the AMF count")
check(run_score({f"p{i}": ["PLANT"] for i in range(200)})["verdict"] == "fail",
      "200 plant pieces and no fungus: fail")
check(run_score({})["verdict"] == "unchecked", "a run with no pieces at all: unchecked")
r = run_score({f"p{i}": None for i in range(200)})
check(r["placed"] == 0 and r["unplaced"] == 200 and r["verdict"] == "unchecked",
      "pieces that VSEARCH placed nowhere do not count towards e")
r = run_score({f"p{i}": ["BACT"] for i in range(300)})
check(r["other"] == 300 and r["amf"] == 0 and r["verdict"] == "fail",
      "a bacterial culture with plenty of placed SSU does fail; it is the one with none that cannot")

# an AMF piece counts as a fungal piece too, as a >= f/10 reads
r = run_score({"a": ["AMF1"], "f": ["FUN1"]})
check(r["amf"] == 1 and r["fungal"] == 2, "an AMF piece is counted among the fungal pieces")

# the 60 bp floor
r = H.score({"short": "A" * 59, "ok": "A" * 60}, {"short": [("AMF1", 99.0)], "ok": [("AMF1", 99.0)]}, TAX)
check(r["short"] == 1 and r["pieces"] == 1 and r["amf"] == 1,
      "a piece under 60 bp is dropped before placement, and 60 bp itself is kept")

# the genus the script reports
r = run_score({**{f"g{i}": ["AMF2"] for i in range(12)}, **{f"r{i}": ["AMF1"] for i in range(3)}})
check(r["amf_genus"] == "Gigaspora" and r["amf_genus_pieces"] == 12, "the most common AMF genus is reported")
r = run_score({f"f{i}": ["FUN1"] for i in range(12)})
check(r["amf_genus"] == "" and r["top_genus"] == "Fusarium" and r["top_genus_pieces"] == 12,
      "a run with no AMF reports no AMF genus, and its commonest genus of any kind shows what it really is")
check(run_score({f"p{i}": ["PLANT"] for i in range(5)})["top_genus"] == "Lotus",
      "the commonest genus is read for a plant too")

# the SILVA name count
t = Path(tempfile.mkdtemp())
try:
    lines = ["accession\tpath\n"] + [f"{k}\t{';'.join(v)}\n" for k, v in TAX.items()]
    (t / "taxonomy.tsv").write_text("".join(lines))
    names, genera = H.silva_names(t / "taxonomy.tsv")
    check(names["Glomeromycotina"] == 2 and names["Glomeromycota"] == 1 and names["Glomeromycetes"] == 3,
          f"the three AMF names are counted one record at a time ({dict(names)})")
    check(genera["Rhizophagus"] == 1 and genera["Gigaspora"] == 1 and "Glomus" not in genera,
          "the genera counted are those whose organism name begins with them")
    # why_unchecked: the two quite different things that "unchecked" covers, from the counts alone
    short_only = {"verdict": "unchecked", "pieces": 0, "short": 625, "unplaced": 0, "placed": 0}
    check(str(H.MIN_PIECE_BP) in H.why_unchecked(short_only) and "too short" in H.why_unchecked(short_only),
          f"a run whose pieces are all under the floor says so ({H.why_unchecked(short_only)})")
    thin = {"verdict": "unchecked", "pieces": 40, "short": 10, "unplaced": 35, "placed": 5}
    check("5 pieces placed" in H.why_unchecked(thin) and str(H.FAIL_PLACED) in H.why_unchecked(thin),
          f"a run with pieces placed but too few says that instead ({H.why_unchecked(thin)})")
    check(H.why_unchecked({"verdict": "pass", "pieces": 0, "short": 9}) == "",
          "and a run that was checked has no reason to give")
    check(H.why_unchecked({"verdict": "unchecked", "pieces": 0, "short": 0, "placed": 0})
          == "no eukaryotic SSU pieces at all",
          "a run with no pieces at all is distinguished from one whose pieces were too short")
    # the real rows that prompted this: all short, none placed, none unplaced
    for pieces, short in ((0, 625), (0, 34)):
        r = {"verdict": "unchecked", "pieces": pieces, "short": short, "unplaced": 0, "placed": 0}
        check("too short" in H.why_unchecked(r), f"the Ottawa-style row ({short} short) reads as too short")

    tax = H.load_taxonomy(t / "taxonomy.tsv", {"AMF1", "FUN1"})
    check(tax["AMF1"] == TAX["AMF1"], "load_taxonomy splits a path into its names")

    # place_labels() must give exactly what place() + score() gave, batch for batch. Written batches are
    # reused as they are, so hand-made ones stand in for VSEARCH and nothing is run.
    pieces = {f"q{i:04d}": "A" * 120 for i in range(H.BATCH + 7)}       # two batches, the second a part
    pieces["short"] = "A" * (H.MIN_PIECE_BP - 1)
    names = sorted(pieces)
    last_q = sorted(n for n in pieces if n.startswith("q"))[-1]           # in the second batch
    rows = {"q0000": [("AMF1", 99.0), ("AMF2", 99.0)], "q0001": [("FUN1", 99.0)],
            "q0002": [("AMF1", 80.0)], "q0003": [("AMF1", 99.0), ("PLANT", 99.0)],
            last_q: [("AMF2", 96.0)]}
    pw = t / "place"
    pw.mkdir()
    for k in range(0, len(names), H.BATCH):
        lines = [f"{n}\t{tgt}\t{idy}\n" for n in names[k:k + H.BATCH] for tgt, idy in rows.get(n, [])]
        (pw / f"{k // H.BATCH:05d}.tsv").write_text("".join(lines))
    pargs = types.SimpleNamespace(taxonomy=t / "taxonomy.tsv", vsearch="false", threads=1,
                                  silva=t / "nope.fasta")
    log = t / "vsearch.log"
    hits = H.place(pieces, pw, pargs, log)
    old = H.score(pieces, hits, H.load_taxonomy(pargs.taxonomy, {x for v in hits.values() for x, _ in v}))
    labels = H.place_labels(pieces, pw, pargs, log)
    new = H.score_labels(pieces, labels)
    check(old == new, f"place_labels and score_labels give exactly place and score's row\n   {old}\n   {new}")
    check(new["placed"] == 5 and new["unplaced"] == H.BATCH + 2 and new["short"] == 1,
          f"over two batches, with a placed piece in each ({new['placed']} placed, {new['short']} short)")
    tax_all = H.load_taxonomy(pargs.taxonomy, {x for v in rows.values() for x, _ in v})
    check(all(labels[q] == H.piece_label(hs, tax_all) for q, hs in rows.items()),
          "and label every placed piece exactly as piece_label does on the same hits")
    check(labels["q0000"] == ("amf", None) and labels["q0003"] == ("other", None)
          and labels[last_q] == ("amf", "Gigaspora"),
          f"across genera no genus is named, a mixed piece is other, one genus is named ({labels[last_q]})")
    check(not log.exists(), "with every batch already written, VSEARCH is never run")

    # Sampling (section 5, choice 5): the same pieces every time, and a verdict only where it is decisive
    many = {f"p{i:05d}": "A" * 120 for i in range(10_000)}
    s1 = H.sample_of(many, "SRR1", 3000)
    check(len(s1) == 3000 and s1 == H.sample_of(many, "SRR1", 3000),
          "sample_of draws the asked-for number, and the same pieces on a rerun")
    check(H.sample_of(many, "SRR2", 3000) != s1, "a different run draws different pieces")
    check(set(s1) <= set(many) and all(many[k] == v for k, v in s1.items()),
          "and the pieces it draws are the run's own")
    check(H.sample_of({"a": "AC"}, "SRR1", 3000) == {"a": "AC"}, "a run with fewer pieces than asked keeps all")

    # sample_stands: clear of both thresholds either way, or the run is placed in full
    check(H.sample_stands({"amf": 1, "fungal": 1, "placed": 2930}),
          "an estimate far past the fail floor stands (SRR15311779's own numbers)")
    check(not H.sample_stands({"amf": 1, "fungal": 1, "placed": 120}),
          "one just past the fail floor does not: halved it would read unchecked")
    check(not H.sample_stands({"amf": 12, "fungal": 20, "placed": 400}),
          "nor one just past the pass floor of 10 AMF pieces")
    check(H.sample_stands({"amf": 60, "fungal": 100, "placed": 400}),
          "a comfortable pass stands, and the share test cannot be moved by scaling")
    check(H.sample_stands({"amf": 1, "fungal": 2, "placed": 9}),
          "and so does a run with almost nothing placed, which is unchecked either way")
    for bad in ({"amf": 1, "fungal": 1, "placed": 100}, {"amf": 10, "fungal": 10, "placed": 400}):
        check(not H.sample_stands(bad), f"a count sitting exactly on a threshold is never decisive ({bad})")

    # check_run end to end: the sample alone where it is decisive, the whole run where it is not
    def batches_for(names, folder, rows):
        folder.mkdir(parents=True, exist_ok=True)
        for k in range(0, len(names), H.BATCH):
            folder.joinpath(f"{k // H.BATCH:05d}.tsv").write_text(
                "".join(f"{n}\t{tgt}\t{idy}\n" for n in names[k:k + H.BATCH] for tgt, idy in rows.get(n, [])))

    for case, hit, want_full in (("decisive", [("PLANT", 99.0)], False),
                                 ("borderline", [("PLANT", 99.0)], True)):
        d = t / f"run_{case}"
        d.mkdir()
        run, size, n = f"SRR{case}", 1000, 100
        pieces = {f"p{i:05d}": "A" * 120 for i in range(size)}
        (d / f"{run}.fasta").write_text("".join(f">{k}\n{v}\n" for k, v in sorted(pieces.items())))
        drawn = sorted(H.sample_of(pieces, run, n))
        # decisive: every sampled piece placed -> est 1,000, ten times the floor. borderline: ten placed
        # -> est 100, exactly the floor, so the run must be placed in full.
        rows2 = {q: hit for q in (drawn if case == "decisive" else drawn[:10])}
        batches_for(drawn, d / "host" / "place" / run / "sample", rows2)
        batches_for(sorted(pieces), d / "host" / "place" / run / "all", {q: hit for q in sorted(pieces)[:97]})
        cargs = types.SimpleNamespace(out=d, taxonomy=t / "taxonomy.tsv", vsearch="false",
                                      threads=1, silva=t / "nope.fasta", sample=n, keep_batches=True)
        got = H.check_run(run, d / f"{run}.fasta", cargs)
        check(got["of_pieces"] == size, f"{case}: the row carries the run's own piece count")
        check((got["sampled"] == size) is want_full,
              f"{case}: sampled is {got['sampled']} of {size}, and the run was "
              f"{'placed in full' if want_full else 'settled on the sample'}")
        check(got["verdict"] == ("unchecked" if want_full else "fail"),
              f"{case}: the verdict is {got['verdict']}")
        check((d / "host" / f"{run}.json").exists(), f"{case}: the row is written for the rerun")
    try:
        H.load_taxonomy(t / "taxonomy.tsv", {"AMF1", "NOPE"})
        fails.append("refusal, a target missing from taxonomy.tsv: the script went on")
    except RuntimeError as e:
        check("not in" in str(e), f"refusal, a missing target: message {e!r}")
finally:
    shutil.rmtree(t, ignore_errors=True)

# reading a FASTA
t = Path(tempfile.mkdtemp())
try:
    (t / "a.fasta").write_text(">p1 some words\nACGT\nACGT\n>p2\nTTTT\n")
    check(H.read_fasta(t / "a.fasta") == {"p1": "ACGTACGT", "p2": "TTTT"},
          "a FASTA is read by its first word, with sequences joined over lines")
    (t / "b.fasta").write_text(">p1\nACGT\n>p1\nTTTT\n")
    try:
        H.read_fasta(t / "b.fasta")
        fails.append("refusal, a repeated piece name: the script went on")
    except ValueError as e:
        check("twice" in str(e), f"refusal, a repeated piece name: message {e!r}")
finally:
    shutil.rmtree(t, ignore_errors=True)

# stage 1a scoring
rows = [{"run": "R_PASS", "verdict": "pass", "amf": 50, "fungal": 60, "placed": 200},
        {"run": "R_UNCH", "verdict": "unchecked", "amf": 2, "fungal": 3, "placed": 9},
        {"run": "R_FAIL", "verdict": "fail", "amf": 0, "fungal": 150, "placed": 300},
        {"run": "R_FEW", "verdict": "unchecked", "amf": 0, "fungal": 0, "placed": 1}]
for c in H.COLS:
    for r in rows:
        r.setdefault(c, "" if c.endswith("genus") else 0)
names, genera = {n: 1 for n in H.AMF_NAMES}, {"Gigaspora": 1, "Rhizophagus": 1, "Diversispora": 1}


def staged(expected):
    return H.report(rows, expected, names, genera, ["x"])


md = staged([{"run": "R_PASS", "expect": "pass"}, {"run": "R_UNCH", "expect": "pass"},
             {"run": "R_FAIL", "expect": "fail"}, {"run": "R_FEW", "expect": "few"}])
check("**Stage 1a passes.**" in md, "stage 1a passes when every run is as expected")
check("| R_UNCH | pass | unchecked |" in md and "| yes |" in md,
      "an expected-pass run that comes out unchecked still counts as passing")
check("does not pass" in staged([{"run": "R_FAIL", "expect": "pass"}]),
      "an expected-pass run that fails stops the stage")
check("does not pass" in staged([{"run": "R_PASS", "expect": "fail"}]),
      "an expected-fail run that passes stops the stage")
check("not run" in staged([{"run": "R_MISSING", "expect": "pass"}])
      and "does not pass" in staged([{"run": "R_MISSING", "expect": "pass"}]),
      "a run on the list that was not run stops the stage")
check("does not pass" in staged([{"run": "R_FAIL", "expect": "few"}]),
      "a run expected to have too little SSU but that failed stops the stage")
check("| Glomeromycotina | 1 |" in md and "Gigaspora (1)" in md,
      "the report counts the AMF names in SILVA and the host genera among them")
plain = H.report(rows, None, names, genera, ["x"])
check("Stage 1a" not in plain and "## Every run" in plain,
      "without an expected list the report is just the verdicts")

# =================================================================== part 2 ===
# the committed expected list against Phase 0's own tables
phase0 = root / "phase0"
if not (phase0 / "t1" / "runs.tsv").exists():
    print("part 2 skipped: no phase0/ checkout", file=sys.stderr)
else:
    def p0(path):
        with open(phase0 / path, newline="") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    exp = {r["run"]: r["expect"] for r in H.read_tsv(root / "survey" / "expected_hosts.tsv")}
    want = {}
    for r in p0("t1/runs.tsv"):
        want[r["run"]] = "fail" if r["unit"] == "Lotus plant-only roots" else "pass"
    for r in p0("t2/runs.tsv"):
        want[r["run"]] = "pass"
    for r in p0("t3/runs.tsv"):
        if r["lab"] == "Ottawa":
            want[r["run"]] = "pass"
    for r in p0("t5/runs.tsv"):
        if r["kind"] == "DNA":
            want[r["run"]] = "fail"
    want["SRR25463646"] = want["SRR34318875"] = "fail"
    want["SRR23819454"] = want["SRR23819564"] = "few"
    check(exp == want, f"expected_hosts.tsv is Phase 0's runs ({len(exp)} rows, {len(want)} wanted; "
                       f"differences: {sorted(set(exp.items()) ^ set(want.items()))[:6]})")
    check(all(r["why"].strip() for r in H.read_tsv(root / "survey" / "expected_hosts.tsv")),
          "every row of expected_hosts.tsv says why")
    out = {r["unit"] for r in p0("t3/runs.tsv") if r["lab"] != "Ottawa"}
    check(not (set(exp) & {r["run"] for r in p0("t3/runs.tsv") if r["lab"] != "Ottawa"
                           and r["run"] not in ("SRR23819454", "SRR23819564")}),
          f"T3's outside sets are not scored ({sorted(out)})")
    text = (root / "PROTOCOL.md").read_text()
    for run in ("SRR25463646", "SRR34318875"):
        check(run in text, f"PROTOCOL.md section 7 names {run}")

# =================================================================== part 3 ===
# scripts/run_stage1a.py: the parts that need no reads, no SSUplex and no VSEARCH
R1A = None
if (root / "phase0" / "scripts" / "run_t1.py").exists():
    spec1a = importlib.util.spec_from_file_location("run_stage1a", root / "scripts" / "run_stage1a.py")
    R1A = importlib.util.module_from_spec(spec1a)
    spec1a.loader.exec_module(R1A)
    check(R1A.__version__ == "0.1", "run_stage1a.py is v0.1")
    p0 = R1A.phase0_modules(root / "phase0")
    check(p0.T.SPOTS == {"short": 20_000_000, "hifi": 1_000_000},
          "the spot caps come from Phase 0's run_t1.py, not from a copy here")

    t = Path(tempfile.mkdtemp())
    try:
        fq = t / "x_1.fastq"
        fq.write_bytes(b"@READ1 extra words\nACGTACGT\n+\nIIIIIIII\n"
                       b"@READ2\n\n+\n\n"
                       b"@READ3 more\nTTTT\n+\nIIII\n")
        n = R1A.write_fasta(fq, t / "x.fasta", p0)
        check(n == 3, f"write_fasta counts every read, zero-length ones included ({n})")
        check((t / "x.fasta").read_text() == ">READ1\nACGTACGT\n>READ3\nTTTT\n",
              "write_fasta names a read by its first word and leaves out a read of length 0")

        # pieces_of does not fetch when the pieces are already written
        work = t / "work"
        (work / "pieces").mkdir(parents=True)
        (work / "pieces" / "SRRX.fasta").write_text(">p\nACGT\n")
        (work / "pieces" / "SRRX.ssuplex.json").write_text('{"run": "SRRX", "reads": 7, "per_origin": {}}')
        boom = types.SimpleNamespace(
            T=types.SimpleNamespace(SPOTS=p0.T.SPOTS,
                                    fetch=lambda *a, **k: (_ for _ in ()).throw(AssertionError("fetched"))),
            AR=p0.AR, DB=p0.DB, M=p0.M)
        args = types.SimpleNamespace(work=work, keep_reads=False)
        try:
            got = R1A.pieces_of("SRRX", {"platform": "short"}, args, boom)
            check(got["reads"] == 7, "pieces_of reads the summary again instead of fetching the run twice")
        except AssertionError:
            fails.append("pieces_of fetched a run whose pieces were already written")

        # A failing SSUplex must leave the reads where they are, so the retry does not fetch them again
        work2 = t / "work2"
        (work2 / "pieces").mkdir(parents=True)
        reads2 = work2 / "reads" / "SRRY"

        def fake_fetch(run, reads_dir, spots, args, _r=reads2):
            _r.mkdir(parents=True, exist_ok=True)
            (_r / "SRRY_1.fastq").write_bytes(b"@READ1\nACGT\n+\nIIII\n")
            (_r / "fetch.json").write_text('{"run": "SRRY", "spots": 1}')
            return {"run": "SRRY", "spots": 1, "files": ["SRRY_1.fastq"],
                    "bytes": {"SRRY_1.fastq": 30}}, True

        broken = types.SimpleNamespace(
            T=types.SimpleNamespace(SPOTS=p0.T.SPOTS, fetch=fake_fetch), AR=p0.AR, DB=p0.DB,
            M=types.SimpleNamespace(first_word=p0.M.first_word,
                                    ssuplex_cmd=lambda fa, prefix, args, db: ["false"]))
        args2 = types.SimpleNamespace(work=work2, keep_reads=False, db_manifest={}, ssuplex="false", threads=1)
        try:
            R1A.pieces_of("SRRY", {"platform": "short"}, args2, broken)
            fails.append("pieces_of did not fail when SSUplex failed")
        except RuntimeError:
            check((reads2 / "fetch.json").exists(),
                  "a failing SSUplex leaves the reads on disk, so the retry does not fetch them again")
            check(not (work2 / "pieces" / "SRRY.fasta").exists(),
                  "and writes no pieces file for the run that failed")

        # The success path: the pieces are written, and the reads go only when --keep-reads is off
        def fake_ok(fa, prefix, args, db):
            return ["sh", "-c", f"printf 'total input reads: 1\\nPer-origin counts:\\neukaryota 1\\n' "
                                f"> '{prefix}.summary.txt'; printf '>p\\nACGT\\n' > '{prefix}.{R1A.PIECES}.fasta'"]

        for keep in (True, False):
            w = t / f"work_keep_{keep}"
            (w / "pieces").mkdir(parents=True)
            r = w / "reads" / "SRRZ"

            def fetch_z(run, reads_dir, spots, args, _r=r):
                _r.mkdir(parents=True, exist_ok=True)
                (_r / "SRRZ_1.fastq").write_bytes(b"@READ1\nACGT\n+\nIIII\n")
                (_r / "fetch.json").write_text('{"run": "SRRZ", "spots": 1}')
                return {"run": "SRRZ", "spots": 1, "files": ["SRRZ_1.fastq"],
                        "bytes": {"SRRZ_1.fastq": 30}}, True

            good = types.SimpleNamespace(
                T=types.SimpleNamespace(SPOTS=p0.T.SPOTS, fetch=fetch_z), AR=p0.AR, DB=p0.DB,
                M=types.SimpleNamespace(first_word=p0.M.first_word, ssuplex_cmd=fake_ok))
            got = R1A.pieces_of("SRRZ", {"platform": "short"},
                                types.SimpleNamespace(work=w, keep_reads=keep, db_manifest={},
                                                      ssuplex="sh", threads=1), good)
            check(got["per_origin"] == {"eukaryota": 1} and got["reads"] == 1,
                  f"pieces_of returns SSUplex's counts (--keep-reads {keep})")
            check((w / "pieces" / "SRRZ.fasta").read_text() == ">p/1\nACGT\n",
                  f"and writes the run's pieces, named for the mate (--keep-reads {keep})")
            check((r / "fetch.json").exists() is keep,
                  f"the reads are {'kept' if keep else 'deleted'} with --keep-reads {keep}")

        # Both mates of a spot carry the same first word, so the pieces are named for their mate
        seen = set()
        one = R1A.tag_pieces(">SRR1.2913 len=100\nACGT\n>SRR1.5 x\nTTTT\n", "1", seen)
        two = R1A.tag_pieces(">SRR1.2913 len=90\nGGGG\n", "2", seen)
        check(one + two == ">SRR1.2913/1\nACGT\n>SRR1.5/1\nTTTT\n>SRR1.2913/2\nGGGG\n",
              "tag_pieces names each piece for its mate, so the two mates can go in one file")
        check(R1A.tag_pieces(">SRR1.7\nAA\n>SRR1.7\nCC\n", "1", set())
              == ">SRR1.7/1\nAA\n>SRR1.7/1.2\nCC\n",
              "and a name repeated inside one mate still comes out unique")
        pf = t / "pieces_both_mates.fasta"
        pf.write_text(one + two)
        check(len(H.read_fasta(pf)) == 3, "and the host check reads all three pieces")

        # repair_pieces rescues a file the old code wrote, so nothing has to be fetched again
        bad = t / "bad.fasta"
        bad.write_text(">SRR1.2913 a\nACGT\n>SRR1.5\nTTTT\n>SRR1.2913 b\nGGGG\n>SRR1.2913 c\nCCCC\n")
        n = R1A.repair_pieces(bad)
        got = H.read_fasta(bad)
        check(n == 2 and len(got) == 4 and sorted(got.values()) == ["ACGT", "CCCC", "GGGG", "TTTT"],
              f"repair_pieces makes a written file's names unique and keeps every piece ({n} changed)")
        check(R1A.repair_pieces(bad) == 0, "and changes nothing the second time")
        good = t / "good.fasta"
        good.write_text(">a\nAC\n>b\nGT\n")
        check(R1A.repair_pieces(good) == 0 and good.read_text() == ">a\nAC\n>b\nGT\n",
              "and leaves a file whose names are already unique exactly as it is")
    finally:
        shutil.rmtree(t, ignore_errors=True)
else:
    print("part 3 skipped: no phase0/ checkout", file=sys.stderr)

# ==============================================================================

# ================================================================== part 4 ===
def part4():
    """The fetch-ahead: one run's reads come down while the run before it is placed, and the loop never
    starts a run whose fetch is still running."""
    print("part 4: fetching a run ahead")
    t = Path(tempfile.mkdtemp())
    try:
        work, db, survey = t / "work", t / "db", t / "survey"
        for d in (work, db / "silva", survey):
            d.mkdir(parents=True)
        (db / "manifest.json").write_text("{}")
        (db / "silva" / "fasta.fa").write_text(">x\nACGT\n")
        (db / "silva" / "tax.tsv").write_text("accession\tpath\n")
        (db / "silva" / "manifest.json").write_text(json.dumps(
            {"fasta": str(db / "silva" / "fasta.fa"), "taxonomy": str(db / "silva" / "tax.tsv")}))
        runs = [f"SRR{i}" for i in range(4)]
        done_run = "SRRdone"                          # already placed in an earlier pass: never fetch it
        runs.insert(2, done_run)
        (work / "pieces").mkdir(parents=True, exist_ok=True)
        (work / "pieces" / f"{done_run}.fasta").write_text(">p/1\nACGT\n")
        (work / "pieces" / f"{done_run}.ssuplex.json").write_text('{"per_origin": {}, "reads": 1}')
        (survey / "expected_hosts.tsv").write_text(
            "run\texpect\tplatform\twhy\n" + "".join(f"{r}\tpass\tshort\ttest\n" for r in runs))

        events, lock = [], threading.Lock()

        def note(what, run):
            with lock:
                events.append((what, run))

        def fake_fetch(run, reads, spots, args):
            note("fetch starts", run)
            time.sleep(0.25)                          # the download
            note("fetch ends", run)
            (reads / run).mkdir(parents=True, exist_ok=True)
            (reads / run / "fetch.json").write_text("{}")
            return {"run": run, "spots": 1}, True

        def fake_pieces(run, want, args, p0):
            note("run starts", run)
            if (args.work / "pieces" / f"{run}.fasta").exists() \
                    and (args.work / "pieces" / f"{run}.ssuplex.json").exists():
                note("run ends", run)                 # as the real pieces_of returns early
                return {"per_origin": {R1A.PIECES: 1}, "reads": 1, "seconds": {}}
            if not (args.work / "reads" / run / "fetch.json").exists():
                raise AssertionError(f"{run} was processed before its reads were fetched")
            time.sleep(0.25)                          # fasta and SSUplex
            (args.work / "pieces" / f"{run}.fasta").write_text(">p/1\nACGT\n")
            note("run ends", run)
            return {"per_origin": {R1A.PIECES: 1}, "reads": 1, "seconds": {"fetch": 0.25}}

        real_modules, real_pieces = R1A.phase0_modules, R1A.pieces_of
        real_check = R1A.H.check_run          # run_stage1a holds its own host_check module
        try:
            R1A.phase0_modules = lambda _: types.SimpleNamespace(
                T=types.SimpleNamespace(SPOTS={"short": 1}, fetch=fake_fetch), AR=None, DB=None, M=None)
            R1A.pieces_of = fake_pieces
            R1A.H.check_run = lambda run, fasta, args: {"run": run, "verdict": "pass", "amf": 1, "fungal": 1,
                                                    "placed": 1}
            R1A.main(["--work", str(work), "--db", str(db), "--survey", str(survey),
                      "--phase0", str(root / "phase0"), "--fastq-dump", "sh", "--ssuplex", "sh",
                      "--vsearch", "sh", "--retry-passes", "0", "--only"] + runs)
        finally:
            R1A.phase0_modules, R1A.pieces_of = real_modules, real_pieces
            R1A.H.check_run = real_check

        order = [f"{w}:{r}" for w, r in events]
        check([r for w, r in events if w == "run starts"] == runs,
              f"the runs are processed in order ({len(events)} events)")
        # the proof of overlap: SRR1's fetch starts before SRR0 has finished being processed
        check(order.index("fetch starts:SRR1") < order.index("run ends:SRR0"),
              "the next run's fetch starts while this one is still being processed")
        for r in runs:
            if r == done_run:
                continue                              # never fetched, so there is nothing to wait for
            check(order.index("fetch ends:" + r) < order.index("run starts:" + r),
                  f"{r} is not processed until its own fetch has finished")
        check(sum(1 for w, r in events if w == "fetch starts") == len(runs) - 1,
              "every run is fetched exactly once")
        check("fetch starts:" + done_run not in order,
              "a run whose pieces are already written is never fetched, so a restart costs no download")

        # A run that will not fetch must not end the others (one killed a job 40 runs in, 2026-12-22)
        bad = "SRRbad"
        runs2 = runs[:2] + [bad] + runs[2:]
        (survey / "expected_hosts.tsv").write_text(
            "run\texpect\tplatform\twhy\n" + "".join(f"{r}\tpass\tshort\ttest\n" for r in runs2))
        w2 = t / "work_bad"
        (w2 / "pieces").mkdir(parents=True)

        def pieces_or_die(run, want, args, p0):
            if run == bad:
                raise RuntimeError(f"{run}: fastq-dump failed 3 times")
            return fake_pieces(run, want, args, p0)

        def fetch2(run, reads, spots, args):
            if run == bad:
                raise RuntimeError(f"{run}: fastq-dump failed 3 times")
            return fake_fetch(run, reads, spots, args)

        real2, real_check2 = R1A.pieces_of, R1A.H.check_run
        try:
            R1A.pieces_of = pieces_or_die
            R1A.H.check_run = lambda run, fasta, args: {"run": run, "verdict": "pass", "amf": 1,
                                                        "fungal": 1, "placed": 1}
            R1A.phase0_modules = lambda _: types.SimpleNamespace(
                T=types.SimpleNamespace(SPOTS={"short": 1}, fetch=fetch2), AR=None, DB=None, M=None)
            got2 = R1A.main(["--work", str(w2), "--db", str(db), "--survey", str(survey),
                             "--phase0", str(root / "phase0"), "--fastq-dump", "sh", "--ssuplex", "sh",
                             "--vsearch", "sh", "--retry-passes", "0", "--only"] + runs2)
            done2 = [r["run"] for r in got2]
            check(len(done2) == len(runs), f"the other {len(runs)} runs finish when one cannot be fetched "
                                           f"({len(done2)} done)")
            check(bad not in done2, "and the one that failed has no row, so the next pass tries it again")

            # and a retry pass picks up a run that failed only because the network was briefly down
            tries = {"n": 0}

            def flaky(run, want_, args, p0):
                if run == bad:
                    tries["n"] += 1
                    if tries["n"] < 2:                # fails the first pass, works on the retry
                        raise RuntimeError(f"{run}: fastq-dump failed 3 times")
                return fake_pieces(run, want_, args, p0)

            R1A.pieces_of = flaky
            R1A.phase0_modules = lambda _: types.SimpleNamespace(   # the fetch works; only the run fails
                T=types.SimpleNamespace(SPOTS={"short": 1}, fetch=fake_fetch), AR=None, DB=None, M=None)
            w3 = t / "work_retry"
            (w3 / "pieces").mkdir(parents=True)
            got3 = R1A.main(["--work", str(w3), "--db", str(db), "--survey", str(survey),
                             "--phase0", str(root / "phase0"), "--fastq-dump", "sh", "--ssuplex", "sh",
                             "--vsearch", "sh", "--retry-passes", "1", "--retry-wait", "0",
                             "--only"] + runs2)
            check(bad in [r["run"] for r in got3],
                  f"a retry pass recovers a run that failed on a blip ({tries['n']} attempts)")
            check(len(got3) == len(runs2), f"and every run then has a row ({len(got3)} of {len(runs2)})")
        except SystemExit as e:
            check(False, f"one failed run ended the whole pass: {e}")
        finally:
            R1A.pieces_of, R1A.H.check_run = real2, real_check2
    finally:
        shutil.rmtree(t, ignore_errors=True)


if R1A is not None:
    part4()

print("\n".join(f"FAIL: {x}" for x in fails) if fails else
      "PASS: check_host_check (the rule at every edge, the genus, the SILVA names, stage 1a scoring, the fetch-ahead; "
      "the committed expected list against Phase 0; and run_stage1a's read handling)")
sys.exit(1 if fails else 0)


