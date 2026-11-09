"""Build small synthetic cases with known answers, for tests and CI.

One construct per case, as a real run has. Its homology arms are copied from a
chosen genome locus, so an on-target insertion can be modelled the way a real
HDR product looks: the arms recombine with the genome and only the cassette
between them is new sequence. An off-target insertion carries the whole
construct, arms included, into an unrelated locus.

Two species shapes are generated: one with Ensembl-style contig names ("1")
and one plant-shaped with "Chr1" plus a small organelle contig, so the
species-agnostic behaviour is exercised rather than assumed.
"""

from __future__ import annotations

import gzip
import random
from dataclasses import dataclass, field
from pathlib import Path

ALPHABET = "ACGT"
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def random_sequence(rng: random.Random, length: int) -> str:
    return "".join(rng.choice(ALPHABET) for _ in range(length))


def revcomp(sequence: str) -> str:
    return sequence[::-1].translate(COMPLEMENT)


def mutate(rng: random.Random, sequence: str, rate: float) -> str:
    """Apply substitutions, insertions and deletions at roughly ONT rates."""
    out: list[str] = []
    for base in sequence:
        draw = rng.random()
        if draw < rate * 0.6:
            out.append(rng.choice(ALPHABET))
        elif draw < rate * 0.8:
            continue
        elif draw < rate:
            out.append(base)
            out.append(rng.choice(ALPHABET))
        else:
            out.append(base)
    return "".join(out)


@dataclass
class Case:
    """A synthetic case plus the answers a correct run must reproduce."""

    name: str
    directory: Path
    genome: Path
    construct: Path
    segments: Path
    annotation: Path
    reads: Path
    arm_locus: tuple[str, int]
    arm_length: int
    sites: list[dict] = field(default_factory=list)
    extra_config: dict = field(default_factory=dict)


def _write_fasta(path: Path, records: list[tuple[str, str]], width: int = 70) -> None:
    with open(path, "w", encoding="utf8") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            for i in range(0, len(sequence), width):
                handle.write(sequence[i : i + width] + "\n")


def _write_fastq(path: Path, reads: list[tuple[str, str]]) -> None:
    with gzip.open(path, "wt", compresslevel=1) as handle:
        for name, sequence in reads:
            handle.write(f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n")


def _write_segments(path: Path, arm: int, anchor: int, payload: int) -> None:
    """Segments of the construct 5'HA - anchor - payload - 3'HA."""
    cursor = 1
    with open(path, "w", encoding="utf8") as handle:
        handle.write("name\tstart\tend\trole\tanchor\n")
        for name, length, role, is_anchor in (
            ("5HA", arm, "homology_5", "no"),
            ("vector_anchor", anchor, "other", "yes"),
            ("payload", payload, "payload", "no"),
            ("3HA", arm, "homology_3", "no"),
        ):
            handle.write(f"{name}\t{cursor}\t{cursor + length - 1}\t{role}\t{is_anchor}\n")
            cursor += length


def _write_annotation(path: Path, contigs: dict[str, int]) -> None:
    with open(path, "w", encoding="utf8") as handle:
        handle.write("##gff-version 3\n")
        for contig, length in contigs.items():
            step = max(length // 4, 1000)
            for gene in range(1, 4):
                start = gene * step
                handle.write(
                    f"{contig}\ttest\tgene\t{start}\t{start + step // 2}\t.\t+\t.\t"
                    f"ID=gene:{contig}g{gene};Name={contig}_GENE{gene}\n"
                )


def build_case(
    directory: Path,
    *,
    name: str,
    contigs: dict[str, int],
    arm_locus: tuple[str, int],
    insertions: list[dict],
    seed: int = 7,
    arm: int = 500,
    anchor: int = 1600,
    payload: int = 1400,
    error_rate: float = 0.06,
    extra_config: dict | None = None,
    foreign_arms: bool = False,
) -> Case:
    """Write one synthetic case to `directory` and return its expected answers.

    `arm_locus` is where the homology arms are copied from. Each entry of
    `insertions` gives `contig`, `pos` (1-based insertion point), `copies`,
    `reads`, `on_target` (the cassette replaces the arms at `arm_locus`), and
    optionally `inverted` to flip the second copy.
    """
    rng = random.Random(seed)
    directory.mkdir(parents=True, exist_ok=True)
    genome = {c: random_sequence(rng, length) for c, length in contigs.items()}

    # The construct: arms taken from the target locus, cassette in between.
    arm_contig, arm_position = arm_locus
    arm5 = genome[arm_contig][arm_position - arm : arm_position]
    arm3 = genome[arm_contig][arm_position : arm_position + arm]
    if foreign_arms:
        arm5, arm3 = random_sequence(rng, arm), random_sequence(rng, arm)
    anchor_sequence = random_sequence(rng, anchor)
    payload_sequence = random_sequence(rng, payload)
    cassette = anchor_sequence + payload_sequence
    construct = arm5 + cassette + arm3

    reads: list[tuple[str, str]] = []
    sites: list[dict] = []
    for index, spec in enumerate(insertions, 1):
        contig = spec["contig"]
        position = spec["pos"]
        copies = spec.get("copies", 1)
        on_target = spec.get("on_target", False)
        inverted = spec.get("inverted", False)

        # backbone_only models another construct of the same project sharing
        # this vector: the anchor integrates, this construct's payload does not.
        if spec.get("backbone_only"):
            unit = arm5 + anchor_sequence + random_sequence(rng, payload) + arm3
        elif on_target:
            unit = cassette
        else:
            unit = construct
        units = [
            revcomp(unit) if inverted and copy == 1 else unit
            for copy in range(copies)
        ]
        insert = "".join(units)
        # Filler: sequence neither the genome nor the construct can claim,
        # sitting between the left flank and the construct.
        insert = random_sequence(rng, spec.get("unclaimed_left", 0)) + insert

        for n in range(spec.get("reads", 4)):
            flank = rng.randint(2600, 4200)
            left = genome[contig][max(0, position - flank) : position]
            right = genome[contig][position : position + flank]
            template = left + insert + right
            if spec.get("stops_before_payload"):
                # Long enough to carry the anchor, but the read ends there.
                template = left + arm5 + anchor_sequence
            if rng.random() < 0.5:
                template = revcomp(template)
            reads.append(
                (f"{name}_site{index}_read{n}", mutate(rng, template, error_rate))
            )

        sites.append(
            {
                "contig": contig,
                "pos": position,
                "copies": copies,
                "on_target": on_target,
                "inverted": inverted,
                "backbone_only": bool(spec.get("backbone_only")),
                "expected_reads": spec.get("reads", 4),
            }
        )

    # Reads with no construct at all; recall must leave these out.
    for n in range(6):
        contig = next(iter(genome))
        start = rng.randint(0, max(0, len(genome[contig]) - 6000))
        reads.append(
            (
                f"{name}_background{n}",
                mutate(rng, genome[contig][start : start + 5000], error_rate),
            )
        )

    paths = {
        "genome": directory / "genome.fa",
        "construct": directory / "construct.fa",
        "segments": directory / "segments.tsv",
        "annotation": directory / "annotation.gff3",
        "reads": directory / "reads.fastq.gz",
    }
    _write_fasta(paths["genome"], list(genome.items()))
    _write_fasta(paths["construct"], [("construct", construct)])
    _write_segments(paths["segments"], arm, anchor, payload)
    _write_annotation(paths["annotation"], contigs)
    _write_fastq(paths["reads"], reads)

    return Case(
        name=name,
        directory=directory,
        arm_locus=arm_locus,
        arm_length=arm,
        sites=sites,
        extra_config=extra_config or {},
        **paths,
    )


def human_like(directory: Path) -> Case:
    """Ensembl-style names: an on-target knock-in, an off-target tandem pair,
    and a site carrying only the shared vector backbone."""
    return build_case(
        directory,
        name="humanlike",
        contigs={"1": 60000, "2": 40000},
        arm_locus=("1", 20000),
        insertions=[
            {"contig": "1", "pos": 20000, "copies": 1, "reads": 5, "on_target": True},
            {"contig": "2", "pos": 15000, "copies": 2, "reads": 4},
            {
                "contig": "2",
                "pos": 30000,
                "copies": 1,
                "reads": 4,
                "backbone_only": True,
            },
        ],
        seed=11,
    )


def plant_like(directory: Path) -> Case:
    """Chr-style names, an organelle contig, a three-copy array and an inversion.

    Both insertions are off-target although the arms do exist in this genome,
    which is the case a junction-shape test would get wrong.
    """
    return build_case(
        directory,
        name="plantlike",
        contigs={"Chr1": 50000, "Chr2": 30000, "ChrC": 3000},
        arm_locus=("Chr1", 18000),
        insertions=[
            {"contig": "Chr1", "pos": 33000, "copies": 3, "reads": 4},
            {"contig": "Chr2", "pos": 12000, "copies": 2, "reads": 3, "inverted": True},
        ],
        seed=23,
        extra_config={"locate": {"non_primary_fraction": 0.1}},
    )


def config_for(case: Case, output: Path, threads: int = 4) -> dict:
    config = {
        "sample": case.name,
        "reads": [str(case.reads)],
        "genome": str(case.genome),
        "construct": str(case.construct),
        "segments": str(case.segments),
        "annotation": str(case.annotation),
        "output": str(output),
        "threads": threads,
    }
    config.update(case.extra_config)
    return config
