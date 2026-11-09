"""Find where the homology arms come from on the genome.

Whether an insertion landed where it was meant to is decided by comparing its
breakpoints with the arms' own genomic locations, so the answer rests on
measured sequence similarity rather than on how the aligner happened to split
a read.
"""

from __future__ import annotations

import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

from .construct import Construct
from .sam import parse_sam_line
from .util import log, warn

MIN_IDENTITY = 0.80
MIN_COVERAGE = 0.50


@dataclass(frozen=True)
class ArmLocus:
    """A place on the genome matching one homology arm."""

    arm: str
    contig: str
    start: int
    end: int
    identity: float

    def distance_to(self, position: int) -> int:
        if self.start <= position <= self.end:
            return 0
        return self.start - position if position < self.start else position - self.end


def locate_arms(construct: Construct, index: str, threads: int) -> list[ArmLocus]:
    """Align each homology arm to the genome and keep the convincing matches."""
    arms = construct.homology
    if not arms or not construct.sequence:
        return []

    with tempfile.TemporaryDirectory() as directory:
        fasta = Path(directory) / "arms.fa"
        with open(fasta, "w", encoding="utf8") as handle:
            for arm in arms:
                handle.write(f">{arm.name}\n{construct.subsequence(arm)}\n")
        done = subprocess.run(
            [
                "minimap2",
                "-ax",
                "map-ont",
                "--secondary=yes",
                "-N",
                "5",
                "-t",
                str(threads),
                index,
                str(fasta),
            ],
            capture_output=True,
            text=True,
        )
    if done.returncode != 0:
        warn(
            "Could not align the homology arms to the genome; on-target calls "
            "will be left blank.\n" + done.stderr.strip()[:400]
        )
        return []

    lengths = {arm.name: arm.length for arm in arms}
    loci: list[ArmLocus] = []
    for line in done.stdout.splitlines():
        alignment = parse_sam_line(line)
        if alignment is None:
            continue
        expected = lengths.get(alignment.qname, 0)
        if alignment.identity < MIN_IDENTITY:
            continue
        if expected and alignment.qlength < MIN_COVERAGE * expected:
            continue
        loci.append(
            ArmLocus(
                arm=alignment.qname,
                contig=alignment.rname,
                start=alignment.rstart + 1,
                end=alignment.rend,
                identity=alignment.identity,
            )
        )

    if loci:
        places = ", ".join(f"{l.arm}@{l.contig}:{l.start:,}" for l in loci[:6])
        log(f"Homology arm location(s) on the genome: {places}")
    else:
        warn(
            "The homology arms do not match this genome, so on/off-target cannot "
            "be judged and target_status is left blank. Check that the arms "
            "belong to this reference."
        )
    return loci
