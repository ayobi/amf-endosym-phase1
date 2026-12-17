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
import importlib.util
import io
import contextlib
import shutil
import sys
import tempfile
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
    tax = H.load_taxonomy(t / "taxonomy.tsv", {"AMF1", "FUN1"})
    check(tax["AMF1"] == TAX["AMF1"], "load_taxonomy splits a path into its names")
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
            check((w / "pieces" / "SRRZ.fasta").read_text() == ">p\nACGT\n",
                  f"and writes the run's pieces (--keep-reads {keep})")
            check((r / "fetch.json").exists() is keep,
                  f"the reads are {'kept' if keep else 'deleted'} with --keep-reads {keep}")
    finally:
        shutil.rmtree(t, ignore_errors=True)
else:
    print("part 3 skipped: no phase0/ checkout", file=sys.stderr)

# ==============================================================================
print("\n".join(f"FAIL: {x}" for x in fails) if fails else
      "PASS: check_host_check (the rule at every edge, the genus, the SILVA names, stage 1a scoring; "
      "the committed expected list against Phase 0; and run_stage1a's read handling)")
sys.exit(1 if fails else 0)
