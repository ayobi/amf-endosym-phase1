#!/usr/bin/env python3
"""The survey's `assigned()`: Phase 0's, with the check for the read files made conditional.

Phase 0's `run_t1.assigned()` reads a finished assign directory and returns the run's mate files and
counts. Before it does, it checks that every input file is still on disk at the path assign.json
recorded, with the same size. For Phase 0 that was free: the reads were there. The survey reuses 143
runs assigned months earlier (PROTOCOL.md 2.5) whose reads have since been deleted to make room, so
that check fails for all of them even though nothing afterwards opens a read.

That nothing opens them is not an assumption. On the reuse path `route_view` links the source's tool
outputs into the view and `route_new` then:

  - skips `mate_fasta` for a mate whose `{stem}.ssuplex.json` is there (and, for DNA,
    `{stem}.singlem_names.txt`), so the FASTQ is never read into a FASTA;
  - gets its rows from `collect_found`, which returns from `{stem}.found.tsv` when that exists and
    never touches the FASTQ;
  - aligns `{stem}.found.fastq.gz`, which is linked from the source.

So the reads are needed exactly when one of those files is missing, and `reads_needed` below tests for
that rather than guessing from `route.json`. When they are needed the check is Phase 0's, unchanged.

What this gives up, stated plainly: the original check tied a cached assign to the bytes it was made
from, and without the files that tie cannot be made good. What still holds is that assign.json records
the platform, the minimap2 version, the index's `refs_md5` and `overlaps.tsv`'s md5, and all four are
still checked here; that `scripts/make_reuse_sources.py` has already confirmed the index is entry 10's
and that the assign was made from the run's own reads; and that an SRA accession is immutable, so any
run can be fetched again and the check made good if it is ever doubted. Each run's table row carries
`inputs_present`, so which runs went through unverified is on the record rather than implied.
"""
import json
from pathlib import Path

__version__ = "0.1"


def stems_of(inputs):
    """The per-mate stem Phase 0 derives from each input's file name."""
    return [Path(i["path"]).name.split(".")[0] for i in inputs]


def missing_outputs(inputs, route_src, dna):
    """The tool outputs a route source would have to hold for the reads never to be opened."""
    if route_src is None:
        return ["(no route source)"]
    want = []
    for stem in stems_of(inputs):
        want += [f"{stem}.ssuplex.json", f"{stem}.found.tsv", f"{stem}.found.fastq.gz"]
        if dna:
            want.append(f"{stem}.singlem_names.txt")
    return [n for n in want if not (route_src / n).exists()]


def reads_needed(inputs, route_src, dna, route_none=False):
    """Whether anything downstream will open this run's read files."""
    if route_none:                      # HiFi: there is no route, so no tool ever sees a read file
        return False
    return bool(missing_outputs(inputs, route_src, dna))


def assigned(adir, platform, ctx, route_src=None, dna=False, route_none=False):
    """Phase 0's `assigned()`, checking the read files only when something will open them.

    adir: the assign directory chosen in `survey/reuse_sources.tsv`.
    route_src: the route directory whose outputs will be linked, or None.
    Returns (files, counts) exactly as Phase 0's does, so callers cannot tell the two apart.
    """
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "phase0" / "scripts"))
    import run_stage0a_m as M2

    a = json.loads((adir / "assign.json").read_text())
    if (a["platform"], a["minimap2"], a["index"]["refs_md5"], a["overlaps_md5"]) != \
            (platform, ctx["minimap2"], ctx["refs_md5"], ctx["overlaps_md5"]):
        raise RuntimeError(f"{adir} was assigned with another platform, minimap2, index or overlaps.tsv")
    if not (adir / "spread.tsv").exists():
        raise RuntimeError(f"{adir} has no spread.tsv: it was assigned before entry 10")
    need = reads_needed(a["inputs"], route_src, dna, route_none)
    files = []
    for inp in a["inputs"]:
        p = Path(inp["path"])
        if need and (not p.is_file() or p.stat().st_size != inp["bytes"]):
            raise RuntimeError(f"{p} is missing or is not the file that was assigned; the route in "
                               f"{route_src} does not hold {', '.join(missing_outputs(a['inputs'], route_src, dna))}")
        files.append((p, inp["reads"]))
    return files, M2.read_counts(adir / "counts.tsv")
