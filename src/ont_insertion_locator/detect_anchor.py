"""Draft a segment table by finding construct regions absent from the genome.

The construct is compared against whichever genome this run uses, so the
anchor is defined per species rather than assumed. Regions with no genomic
similarity are the candidate anchors; the user confirms the draft.
"""

from __future__ import annotations

import subprocess
import tempfile
from pathlib import Path

from .construct import read_single_sequence
from .genome import is_index
from .util import PipelineError, log, require_tools, warn, write_tsv

SEGMENT_COLUMNS = ["name", "start", "end", "role", "anchor"]


def _merge(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[tuple[int, int]] = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def genome_similar_regions(
    construct_fasta: str, genome_fasta: str, options: dict, threads: int
) -> list[tuple[int, int]]:
    """Construct intervals (0-based, half-open) resembling the genome."""
    command = [
        "blastn",
        "-task",
        "blastn",
        "-query",
        construct_fasta,
        "-subject",
        genome_fasta,
        "-outfmt",
        "6 qstart qend pident length",
        "-evalue",
        "1e-5",
        "-num_threads",
        str(threads),
    ]
    done = subprocess.run(command, capture_output=True, text=True)
    if done.returncode != 0:
        raise PipelineError(f"blastn failed:\n{done.stderr.strip()}")
    hits: list[tuple[int, int]] = []
    for line in done.stdout.splitlines():
        qstart, qend, pident, length = line.split("\t")
        if float(pident) < options["min_identity"]:
            continue
        if int(length) < options["min_hit_length"]:
            continue
        lo, hi = sorted((int(qstart) - 1, int(qend)))
        hits.append((lo, hi))
    return _merge(hits)


def candidate_anchors(
    length: int, similar: list[tuple[int, int]], min_length: int
) -> list[tuple[int, int]]:
    """The gaps between genome-similar regions that are long enough to anchor on."""
    gaps: list[tuple[int, int]] = []
    cursor = 0
    for start, end in similar:
        if start - cursor >= min_length:
            gaps.append((cursor, start))
        cursor = max(cursor, end)
    if length - cursor >= min_length:
        gaps.append((cursor, length))
    return gaps


def draft_segments(
    length: int, similar: list[tuple[int, int]], anchors: list[tuple[int, int]]
) -> list[dict]:
    """Lay the construct out as alternating similar and anchor segments."""
    pieces = [(lo, hi, True) for lo, hi in anchors] + [
        (lo, hi, False) for lo, hi in similar
    ]
    pieces.sort()
    rows: list[dict] = []
    counters = {"anchor": 0, "similar": 0}
    cursor = 0
    for lo, hi, is_anchor in pieces:
        if lo > cursor:
            counters["similar"] += 1
            rows.append(
                {
                    "name": f"region_{counters['similar']}",
                    "start": cursor + 1,
                    "end": lo,
                    "role": "other",
                    "anchor": "no",
                }
            )
        kind = "anchor" if is_anchor else "similar"
        counters[kind] += 1
        rows.append(
            {
                "name": f"{'anchor' if is_anchor else 'region'}_{counters[kind]}",
                "start": lo + 1,
                "end": hi,
                "role": "other",
                "anchor": "yes" if is_anchor else "no",
            }
        )
        cursor = max(cursor, hi)
    if cursor < length:
        counters["similar"] += 1
        rows.append(
            {
                "name": f"region_{counters['similar']}",
                "start": cursor + 1,
                "end": length,
                "role": "other",
                "anchor": "no",
            }
        )
    return rows


def run_detect_anchor(config: dict, out_path: Path) -> list[dict]:
    """Write a draft segment table for the user to review and edit."""
    require_tools("blastn")
    genome = config["genome"]
    if is_index(genome):
        raise PipelineError(
            "detect-anchor needs the genome FASTA, not a .mmi index, because it "
            "compares sequence. Point --genome at the FASTA for this step."
        )
    name, sequence = read_single_sequence(config["construct"])
    log(f"Comparing {name} ({len(sequence):,} bp) against {Path(genome).name}")
    options = config["detect_anchor"]
    similar = genome_similar_regions(
        config["construct"], genome, options, config["threads"]
    )
    anchors = candidate_anchors(len(sequence), similar, options["min_anchor_length"])

    if not anchors:
        warn(
            "No region of at least "
            f"{options['min_anchor_length']} bp lacks genomic similarity. "
            "This genome may be repetitive, or the construct may be largely "
            "genomic. Mark an anchor by hand in the segment table, or lower "
            "detect_anchor.min_anchor_length."
        )
    rows = draft_segments(len(sequence), similar, anchors)
    write_tsv(out_path, SEGMENT_COLUMNS, rows)
    log(
        f"Draft segment table written to {out_path} "
        f"({len(anchors)} candidate anchor region(s))"
    )
    log("Review it: name the segments and set role to homology_5/homology_3/payload.")
    return rows
