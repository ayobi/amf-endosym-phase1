#!/usr/bin/env python3
"""Checks `scripts/survey_assign.py`: the read-file check is skipped exactly when nothing opens them.

The point of the test is the "exactly": a variant that always skips the check would be wrong in the
same way as one that never does, so every file route_new relies on is taken away in turn and the
check has to come back each time.

  python3 tests/check_survey_assign.py
"""
import importlib.util
import json
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "phase0" / "scripts"))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


S = load("survey_assign", ROOT / "scripts" / "survey_assign.py")
CTX = {"minimap2": "2.31-r1256", "refs_md5": "a2788e50287328b5ff926d49191ebe3e", "overlaps_md5": "deadbeef"}
fails = []


def ok(cond, what):
    print(("  ok   " if cond else "  FAIL ") + what)
    if not cond:
        fails.append(what)


def setup(d, run="SRR1", mates=2, dna=False, reads_on_disk=False, drop=()):
    """An assign directory and a route source, as the survey would find them."""
    base = Path(d)
    adir, rsrc, reads = base / "assign", base / "route", base / "reads"
    for p in (adir, rsrc, reads):
        p.mkdir(parents=True, exist_ok=True)
    inputs = []
    for i in range(1, mates + 1):
        fq = reads / f"{run}_{i}.fastq.gz"
        fq.write_bytes(b"x" * 100)
        inputs.append({"path": str(fq), "bytes": 100, "reads": 1000 * i})
        if not reads_on_disk:
            fq.unlink()
        stem = f"{run}_{i}"
        for name in (f"{stem}.ssuplex.json", f"{stem}.found.tsv", f"{stem}.found.fastq.gz") + \
                    ((f"{stem}.singlem_names.txt",) if dna else ()):
            if name not in drop:
                (rsrc / name).write_text("x")
    (adir / "assign.json").write_text(json.dumps(
        {"platform": "short", "minimap2": CTX["minimap2"], "overlaps_md5": CTX["overlaps_md5"],
         "index": {"refs_md5": CTX["refs_md5"], "set": "full"}, "inputs": inputs}))
    (adir / "spread.tsv").write_text("lineage\tgenome\tratio\n")
    (adir / "counts.tsv").write_text("lineage\tn\n")
    (rsrc / "route.json").write_text("{}")
    return adir, rsrc


print("1. a complete route source, reads deleted")
with tempfile.TemporaryDirectory() as d:
    adir, rsrc = setup(d)
    ok(not S.reads_needed(json.loads((adir / "assign.json").read_text())["inputs"], rsrc, False),
       "the reads are not needed")
    try:
        files, counts = S.assigned(adir, "short", CTX, rsrc, dna=False)
        ok(len(files) == 2 and files[0][1] == 1000 and files[1][1] == 2000,
           "it returns both mates with the read counts from assign.json, not from the files")
    except RuntimeError as e:
        ok(False, f"it should not raise: {e}")

print("\n2. each output taken away in turn brings the check back")
for dna in (False, True):
    names = ["SRR1_1.ssuplex.json", "SRR1_1.found.tsv", "SRR1_1.found.fastq.gz"] + \
            (["SRR1_1.singlem_names.txt"] if dna else [])
    for name in names:
        with tempfile.TemporaryDirectory() as d:
            adir, rsrc = setup(d, dna=dna, drop=(name,))
            try:
                S.assigned(adir, "short", CTX, rsrc, dna=dna)
                ok(False, f"[{'DNA' if dna else 'RNA'}] without {name} it should raise")
            except RuntimeError as e:
                ok("is missing or is not the file" in str(e) and name in str(e),
                   f"[{'DNA' if dna else 'RNA'}] without {name} it raises and says what is missing")

print("\n3. singlem matters for DNA only")
with tempfile.TemporaryDirectory() as d:
    adir, rsrc = setup(d, dna=False, drop=("SRR1_1.singlem_names.txt",))
    try:
        S.assigned(adir, "short", CTX, rsrc, dna=False)
        ok(True, "an RNA run does not need singlem_names.txt")
    except RuntimeError as e:
        ok(False, f"an RNA run should not need it: {e}")

print("\n4. when the reads are there, a gap in the route is not fatal")
with tempfile.TemporaryDirectory() as d:
    adir, rsrc = setup(d, reads_on_disk=True, drop=("SRR1_1.found.tsv",))
    try:
        S.assigned(adir, "short", CTX, rsrc, dna=False)
        ok(True, "it passes: route_new will read the FASTQ, and the FASTQ is there")
    except RuntimeError as e:
        ok(False, f"it should pass: {e}")

print("\n5. HiFi has no route at all")
with tempfile.TemporaryDirectory() as d:
    adir, _ = setup(d, mates=1)
    try:
        files, _ = S.assigned(adir, "short", CTX, None, route_none=True)
        ok(len(files) == 1, "a run with route none needs neither a route source nor its reads")
    except RuntimeError as e:
        ok(False, f"it should not raise: {e}")
    try:
        S.assigned(adir, "short", CTX, None, route_none=False)
        ok(False, "without route_none and without a source it should raise")
    except RuntimeError as e:
        ok("no route source" in str(e), "no source and a route expected raises, naming the reason")

print("\n6. Phase 0's other checks are untouched")
with tempfile.TemporaryDirectory() as d:
    adir, rsrc = setup(d)
    for field, bad in (("minimap2", "2.0"), ("overlaps_md5", "other")):
        a = json.loads((adir / "assign.json").read_text())
        a[field] = bad
        (adir / "assign.json").write_text(json.dumps(a))
        try:
            S.assigned(adir, "short", CTX, rsrc)
            ok(False, f"a wrong {field} should still raise")
        except RuntimeError as e:
            ok("another platform, minimap2, index" in str(e), f"a wrong {field} still raises")
        a[field] = CTX.get(field, CTX["minimap2"])
        (adir / "assign.json").write_text(json.dumps(a))
    (adir / "spread.tsv").unlink()
    try:
        S.assigned(adir, "short", CTX, rsrc)
        ok(False, "a missing spread.tsv should still raise")
    except RuntimeError as e:
        ok("before entry 10" in str(e), "a missing spread.tsv still raises")

print()
if fails:
    print(f"{len(fails)} FAILED")
    for f in fails:
        print("  - " + f)
    sys.exit(1)
print("all checks passed")
