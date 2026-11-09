"""Recall: one pass over all reads, keeping those that carry the anchor."""

from __future__ import annotations

import gzip
import itertools
import json
import re
import subprocess
from pathlib import Path

from .construct import Construct
from .sam import Alignment, parse_sam_line
from .util import PipelineError, log, write_tsv

HIT_COLUMNS = [
    "read",
    "read_length",
    "anchor",
    "anchor_bp",
    "identity",
    "strand",
    "read_start",
    "read_end",
]
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def anchor_hits(
    alignments: list[Alignment], construct: Construct, options: dict
) -> list[dict]:
    """Return the anchor hits that satisfy the recall thresholds."""
    passing = []
    for alignment in alignments:
        if alignment.identity < options["min_identity"]:
            continue
        for anchor in construct.anchors:
            overlap = min(alignment.rend, anchor.end) - max(alignment.rstart, anchor.start)
            required = (
                options["min_anchor_bp"]
                if options["min_anchor_bp"] is not None
                else options["min_anchor_fraction"] * anchor.length
            )
            if overlap >= required:
                passing.append(
                    {
                        "read": alignment.qname,
                        "read_length": alignment.qlen,
                        "anchor": anchor.name,
                        "anchor_bp": overlap,
                        "identity": f"{alignment.identity:.4f}",
                        "strand": alignment.strand,
                        "read_start": alignment.qstart,
                        "read_end": alignment.qend,
                    }
                )
    return passing


def _record_key(line: str) -> str:
    return line.split("\t", 1)[0]


def _fastq_entry(records: list[str]) -> str | None:
    """Rebuild the original read from the record holding its full sequence."""
    for line in records:
        fields = line.split("\t", 11)
        if fields[9] == "*":
            continue
        flag = int(fields[1])
        sequence, quality = fields[9], fields[10].rstrip("\n")
        if flag & 0x10:
            sequence = sequence[::-1].translate(COMPLEMENT)
            quality = quality[::-1]
        if quality == "*":
            quality = "!" * len(sequence)
        return f"@{fields[0]}\n{sequence}\n+\n{quality}\n"
    return None


def run_recall(config: dict, construct: Construct, outdir: Path) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    options = config["recall"]
    command = [
        "minimap2",
        "-ax",
        "map-ont",
        "-Y",
        "--sam-hit-only",
        "--secondary=no",
        "-t",
        str(config["threads"]),
        config["construct"],
        *config["reads"],
    ]
    log_path = outdir / "minimap2.log"
    reads_path = outdir / "reads.fastq.gz"
    temporary = outdir / "reads.fastq.gz.tmp"

    hits: list[dict] = []
    reads_with_construct_hit = kept = too_short = 0
    log(f"Recall: scanning {len(config['reads'])} read file(s) against the construct")
    with open(log_path, "w", encoding="utf8") as err, gzip.open(
        temporary, "wt", compresslevel=1
    ) as out:
        process = subprocess.Popen(
            command, stdout=subprocess.PIPE, stderr=err, text=True, bufsize=1 << 20
        )
        assert process.stdout is not None
        body = (line for line in process.stdout if not line.startswith("@"))
        for _, group in itertools.groupby(body, key=_record_key):
            records = list(group)
            alignments = [a for a in map(parse_sam_line, records) if a is not None]
            if not alignments:
                continue
            reads_with_construct_hit += 1
            if alignments[0].qlen < config["min_read_length"]:
                too_short += 1
                continue
            passing = anchor_hits(alignments, construct, options)
            if not passing:
                continue
            entry = _fastq_entry(records)
            if entry is None:
                continue
            out.write(entry)
            kept += 1
            hits.extend(passing)
        code = process.wait()
    if code != 0:
        raise PipelineError(f"minimap2 failed during recall; see {log_path}")
    temporary.replace(reads_path)

    scanned = 0
    for match in re.finditer(
        r"mapped (\d+) sequences", log_path.read_text(encoding="utf8")
    ):
        scanned += int(match.group(1))

    write_tsv(outdir / "anchor_hits.tsv", HIT_COLUMNS, hits)
    summary = {
        "reads_scanned": scanned,
        "reads_with_construct_hit": reads_with_construct_hit,
        "reads_below_min_length": too_short,
        "reads_recalled": kept,
    }
    (outdir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    log(f"Recall: {kept} read(s) carry the anchor out of {scanned} scanned")
