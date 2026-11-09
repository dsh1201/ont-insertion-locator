"""Align the recalled reads to the genome and to the construct."""

from __future__ import annotations

import subprocess
from collections import defaultdict
from pathlib import Path

from .sam import Alignment, parse_header_contigs, parse_sam_line
from .util import PipelineError, log

GENOME_BAM = "genome.bam"
CONSTRUCT_BAM = "construct.bam"


def _map_sort(reference: str, reads: Path, bam: Path, threads: int, extra: list[str]) -> None:
    errors = bam.with_suffix(".minimap2.log")
    temporary = bam.with_suffix(".tmp.bam")
    command = [
        "minimap2", "-ax", "map-ont", "-Y", *extra, "-t", str(threads),
        reference, str(reads),
    ]
    with open(errors, "w", encoding="utf8") as err:
        mapper = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=err)
        sorter = subprocess.Popen(
            ["samtools", "sort", "-@", "2", "-o", str(temporary), "-"],
            stdin=mapper.stdout,
            stderr=err,
        )
        assert mapper.stdout is not None
        mapper.stdout.close()
        sort_code = sorter.wait()
        map_code = mapper.wait()
    if map_code != 0 or sort_code != 0:
        raise PipelineError(f"Alignment to {reference} failed; see {errors}")
    temporary.replace(bam)
    subprocess.run(["samtools", "index", str(bam)], check=True)


def align_recalled(config: dict, index: str, reads: Path, outdir: Path) -> None:
    """Produce genome.bam (with secondary hits) and construct.bam."""
    outdir.mkdir(parents=True, exist_ok=True)
    threads = config["threads"]
    log("Aligning recalled reads to the genome")
    _map_sort(index, reads, outdir / GENOME_BAM, threads, ["--secondary=yes", "-N", "5"])
    log("Aligning recalled reads to the construct")
    _map_sort(config["construct"], reads, outdir / CONSTRUCT_BAM, threads, ["--secondary=no"])


def load_bam(path: Path) -> tuple[dict[str, int], dict[str, list[Alignment]]]:
    """Return contig lengths and alignments grouped by read name."""
    done = subprocess.run(
        ["samtools", "view", "-h", str(path)], capture_output=True, text=True
    )
    if done.returncode != 0:
        raise PipelineError(f"samtools could not read {path}: {done.stderr}")
    lines = done.stdout.splitlines()
    grouped: dict[str, list[Alignment]] = defaultdict(list)
    for line in lines:
        alignment = parse_sam_line(line)
        if alignment is not None:
            grouped[alignment.qname].append(alignment)
    return parse_header_contigs(lines), grouped
