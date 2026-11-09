"""Decide, along one read, which stretches are genome and which are construct.

Both alignment sets live on the read's own coordinates. Where they disagree the
construct owns the interval, with one exception: a homology arm whose genome
alignment carries on well past the arm's outer edge is genuine genome sequence,
so the arm is handed back and the junction moves to the arm's inner edge.
"""

from __future__ import annotations

from dataclasses import dataclass

from .construct import HOMOLOGY_3, HOMOLOGY_5, Construct, Segment
from .sam import Alignment

ARM_END_TOLERANCE = 50

GENOME = "genome"
CONSTRUCT = "construct"


@dataclass
class Block:
    """One stretch of a read assigned to the genome or to the construct."""

    kind: str
    aln: Alignment
    candidates: int = 1
    arm_left: bool = False
    arm_right: bool = False

    @property
    def start(self) -> int:
        return self.aln.qstart

    @property
    def end(self) -> int:
        return self.aln.qend


def shared(a: Alignment, b: Alignment) -> int:
    """Read bases covered by both alignments; negative when they are apart."""
    return min(a.qend, b.qend) - max(a.qstart, b.qstart)


def _outer_arm(construct: Construct, aln: Alignment, side: str) -> Segment | None:
    """The homology arm sitting at one end of a construct alignment, if any."""
    if side == "left":
        boundary = aln.rstart if aln.strand == "+" else aln.rend
        role = HOMOLOGY_5 if aln.strand == "+" else HOMOLOGY_3
    else:
        boundary = aln.rend if aln.strand == "+" else aln.rstart
        role = HOMOLOGY_3 if aln.strand == "+" else HOMOLOGY_5
    for segment in construct.homology:
        if segment.role != role:
            continue
        if segment.start - ARM_END_TOLERANCE <= boundary <= segment.end + ARM_END_TOLERANCE:
            return segment
    return None


def _inner_edge(segment: Segment) -> int:
    return segment.end if segment.role == HOMOLOGY_5 else segment.start


def collect_genome(
    alignments: list[Alignment], large_insertion: int, min_block: int
) -> tuple[list[Alignment], list[Alignment]]:
    """Split primary genome alignments at long insertions; keep secondary apart.

    A read whose construct copy is short can align straight across it as one
    record with a long `I` operation. Those bases are not reference sequence,
    so the alignment is cut there.
    """
    primary: list[Alignment] = []
    secondary = [a for a in alignments if a.secondary]
    for aln in alignments:
        if aln.secondary:
            continue
        primary.extend(aln.split_at_insertions(large_insertion))
    return [a for a in primary if a.qlength >= min_block], secondary


def collect_construct(alignments: list[Alignment], min_block: int) -> list[Alignment]:
    """Keep non-overlapping construct alignments, longest-first on conflict."""
    ordered = sorted(
        (a for a in alignments if not a.secondary and a.qlength >= min_block),
        key=lambda a: (-a.qlength, a.qstart),
    )
    kept: list[Alignment] = []
    for aln in ordered:
        clipped: Alignment | None = aln
        for other in kept:
            if clipped is None:
                break
            if shared(clipped, other) <= 0:
                continue
            left = clipped.clipped(clipped.qstart, other.qstart)
            right = clipped.clipped(other.qend, clipped.qend)
            options = [p for p in (left, right) if p is not None]
            clipped = max(options, key=lambda p: p.qlength) if options else None
        if clipped is not None and clipped.qlength >= min_block:
            kept.append(clipped)
    return sorted(kept, key=lambda a: a.qstart)


def is_genomic(aln: Alignment, genomes: list[Alignment], flank: int) -> bool:
    """True when a genome alignment spans this interval with flanks on both sides.

    Such a construct hit is the endogenous locus the construct resembles (a
    homology arm or a payload matching its own gene), not inserted sequence.
    """
    return any(
        shared(aln, g) >= 0.8 * aln.qlength
        and aln.qstart - g.qstart >= flank
        and g.qend - aln.qend >= flank
        for g in genomes
    )


def trim_arms(
    block: Block, genomes: list[Alignment], construct: Construct, flank: int
) -> Block | None:
    """Hand a homology arm back to the genome where the genome continues past it."""
    for side in ("left", "right"):
        segment = _outer_arm(construct, block.aln, side)
        if segment is None:
            continue
        for genome in genomes:
            if shared(block.aln, genome) < 0.5 * segment.length:
                continue
            beyond = (
                block.aln.qstart - genome.qstart
                if side == "left"
                else genome.qend - block.aln.qend
            )
            if beyond < flank:
                continue
            inner = block.aln.ref_to_query(_inner_edge(segment))
            remainder = (
                block.aln.clipped(inner, block.aln.qend)
                if side == "left"
                else block.aln.clipped(block.aln.qstart, inner)
            )
            if remainder is None:
                return None
            block.aln = remainder
            if side == "left":
                block.arm_left = True
            else:
                block.arm_right = True
            break
    return block


def subtract(
    genome: Alignment, owned: list[Block], min_block: int, candidates: int
) -> list[Block]:
    """Cut construct-owned intervals out of a genome alignment."""
    spans = [(genome.qstart, genome.qend)]
    for block in owned:
        updated: list[tuple[int, int]] = []
        for lo, hi in spans:
            if block.end <= lo or block.start >= hi:
                updated.append((lo, hi))
                continue
            if block.start > lo:
                updated.append((lo, block.start))
            if block.end < hi:
                updated.append((block.end, hi))
        spans = updated
    out: list[Block] = []
    for lo, hi in spans:
        if hi - lo < min_block:
            continue
        piece = genome.clipped(lo, hi)
        if piece is not None:
            out.append(Block(GENOME, piece, candidates=candidates))
    return out


def count_candidates(genome: Alignment, secondary: list[Alignment]) -> int:
    """How many places this stretch of read could come from."""
    return 1 + sum(1 for s in secondary if shared(genome, s) >= 0.5 * genome.qlength)
