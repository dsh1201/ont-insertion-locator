"""Turn each read's blocks into junctions and a feature layout.

A junction is any place where a genome block meets a construct block. Its
genome coordinate is the last genomic base before the construct starts, so
reads approaching the same insertion from either direction agree on it.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .blocks import (
    CONSTRUCT,
    GENOME,
    Block,
    collect_construct,
    collect_genome,
    count_candidates,
    is_genomic,
    shared,
    subtract,
    trim_arms,
)
from .construct import HOMOLOGY_5, Construct, Segment
from .sam import Alignment

JUNCTION_COLUMNS = [
    "read",
    "breakpoint_id",
    "contig",
    "pos",
    "genome_side",
    "genome_strand",
    "mapq",
    "candidate_positions",
    "construct_end",
    "construct_pos",
    "construct_strand",
    "orientation",
    "junction_type",
    "read_position",
    "read_gap",
    "gap_explained",
]


@dataclass
class Layout:
    """One read: its blocks, the construct features on it, and its junctions."""

    read: str
    length: int
    blocks: list[Block] = field(default_factory=list)
    features: list[dict] = field(default_factory=list)
    junctions: list[dict] = field(default_factory=list)
    endogenous_only: bool = False

    @property
    def construct_blocks(self) -> list[Block]:
        return [b for b in self.blocks if b.kind == CONSTRUCT]


def project_features(aln: Alignment, construct: Construct, min_bp: int) -> list[dict]:
    """Place construct segments onto the read through one construct alignment."""
    out: list[dict] = []
    for segment in construct.segments:
        lo = max(aln.rstart, segment.start)
        hi = min(aln.rend, segment.end)
        if hi - lo < min(min_bp, segment.length):
            continue
        a = aln.ref_to_query(lo)
        b = aln.ref_to_query(hi)
        out.append(
            {
                "name": segment.name,
                "role": segment.role,
                "anchor": segment.anchor,
                "qstart": min(a, b),
                "qend": max(a, b),
                "strand": aln.strand,
                "construct_start": lo,
                "construct_end": hi,
                "fraction": round((hi - lo) / segment.length, 3),
                "kept": True,
            }
        )
    return out


def arm_at_edge(
    construct: Construct, construct_pos: int, tolerance: int
) -> Segment | None:
    """The homology arm whose inner edge the junction sits on, if any.

    When the arm matches the genome at the insertion site, the aligner gives
    the arm to the genome and the construct alignment begins at the arm's
    inner edge. That is the signature of an intended, arm-mediated insertion,
    whichever reference ended up owning the arm.
    """
    for segment in construct.homology:
        inner = segment.end if segment.role == HOMOLOGY_5 else segment.start
        if abs((construct_pos - 1) - inner) <= tolerance:
            return segment
    return None


def describe_junction(
    left: Block,
    right: Block,
    read: str,
    construct_def: Construct,
    tolerance: int,
) -> dict:
    """Describe the boundary between two adjacent blocks of different kinds."""
    genome_first = left.kind == GENOME
    genome, construct = (left, right) if genome_first else (right, left)
    g, c = genome.aln, construct.aln

    # The genomic base facing the construct: the alignment's far end if the
    # genome lies to the left on the read and runs forward, and so on.
    if genome_first == (g.strand == "+"):
        position, side, from_end = g.rend, "left", True
    else:
        position, side, from_end = g.rstart + 1, "right", False

    if genome_first == (c.strand == "+"):
        construct_pos, construct_end = c.rstart + 1, "5'"
    else:
        construct_pos, construct_end = c.rend, "3'"

    arm = construct.arm_left if genome_first else construct.arm_right
    edge_arm = arm_at_edge(construct_def, construct_pos, tolerance)
    gap = right.start - left.end

    # A gap as long as the arm at this edge is that arm, left unaligned by
    # both references. It explains the gap, so the junction stands; the
    # genomic coordinate is not moved, since whether the arm is genome
    # sequence here is settled by locating the arms, not assumed.
    arm_explains_gap = (
        edge_arm is not None and gap > 0 and abs(gap - edge_arm.length) <= tolerance
    )
    junction_type = "homology_arm" if (arm or edge_arm is not None) else "direct"
    return {
        "read": read,
        "contig": g.rname,
        "pos": position,
        "genome_side": side,
        "genome_strand": g.strand,
        "mapq": g.mapq,
        "candidate_positions": genome.candidates,
        "construct_end": construct_end,
        "construct_pos": construct_pos,
        "construct_strand": c.strand,
        "orientation": "same" if g.strand == c.strand else "opposite",
        "junction_type": junction_type,
        "read_position": left.end,
        "read_gap": gap,
        "gap_explained": "arm" if arm_explains_gap else "",
    }


def build_layout(
    read: str,
    genome_alignments: list[Alignment],
    construct_alignments: list[Alignment],
    construct: Construct,
    config: dict,
) -> Layout:
    """Resolve one read into blocks, features and junctions."""
    options = config["locate"]
    flank = options["homology_min_flank"]
    source = genome_alignments or construct_alignments
    layout = Layout(read, source[0].qlen if source else 0)

    genomes, secondary = collect_genome(
        genome_alignments, options["large_insertion"], options["min_genome_block"]
    )
    hits = collect_construct(construct_alignments, options["min_construct_block"])

    owned: list[Block] = []
    for aln in hits:
        features = project_features(aln, construct, config["structure"]["min_feature_bp"])
        if is_genomic(aln, genomes, flank):
            for feature in features:
                feature["kept"] = False
            layout.features.extend(features)
            continue
        block = trim_arms(Block(CONSTRUCT, aln), genomes, construct, flank)
        if block is None or block.aln.qlength < options["min_construct_block"]:
            for feature in features:
                feature["kept"] = False
            layout.features.extend(features)
            continue
        for feature in features:
            middle = (feature["qstart"] + feature["qend"]) / 2
            feature["kept"] = block.start <= middle < block.end
        layout.features.extend(features)
        owned.append(block)

    if hits and not owned:
        layout.endogenous_only = True

    pieces: list[Block] = []
    for aln in genomes:
        pieces.extend(
            subtract(
                aln,
                owned,
                options["min_genome_block"],
                count_candidates(aln, secondary),
            )
        )

    layout.blocks = sorted(pieces + owned, key=lambda b: (b.start, b.end))
    layout.features.sort(key=lambda f: f["qstart"])
    tolerance = options["homology_edge_tolerance"]
    for left, right in zip(layout.blocks, layout.blocks[1:]):
        if left.kind == right.kind:
            continue
        junction = describe_junction(left, right, read, construct, tolerance)
        gap = junction["read_gap"]
        if abs(gap) <= options["max_junction_gap"] or junction["gap_explained"]:
            layout.junctions.append(junction)
        elif gap <= options["max_unexplained_gap"]:
            # Sequence neither reference claimed lies between the two blocks,
            # so the breakpoint is uncertain by that much; say so rather than
            # drop the junction.
            junction["junction_type"] = "gapped"
            layout.junctions.append(junction)
    return layout


def layouts_for_reads(
    genome_by_read: dict[str, list[Alignment]],
    construct_by_read: dict[str, list[Alignment]],
    construct: Construct,
    config: dict,
) -> list[Layout]:
    """Build a layout for every read that aligned to either reference."""
    names = sorted(set(genome_by_read) | set(construct_by_read))
    return [
        build_layout(
            name,
            genome_by_read.get(name, []),
            construct_by_read.get(name, []),
            construct,
            config,
        )
        for name in names
    ]
