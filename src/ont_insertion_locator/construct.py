"""The construct: its sequence and the table describing its segments."""

from __future__ import annotations

import gzip
from dataclasses import dataclass
from pathlib import Path

from .util import PipelineError, read_tsv

HOMOLOGY_5 = "homology_5"
HOMOLOGY_3 = "homology_3"
ROLES = {HOMOLOGY_5, HOMOLOGY_3, "payload", "other"}
SEGMENT_COLUMNS = ["name", "start", "end", "role", "anchor"]


@dataclass(frozen=True)
class Segment:
    """A construct segment; `start` is 0-based and `end` exclusive internally."""

    name: str
    start: int
    end: int
    role: str
    anchor: bool

    @property
    def length(self) -> int:
        return self.end - self.start

    @property
    def is_homology(self) -> bool:
        return self.role in (HOMOLOGY_5, HOMOLOGY_3)


@dataclass(frozen=True)
class Construct:
    name: str
    length: int
    segments: tuple[Segment, ...]
    sequence: str = ""

    def subsequence(self, segment: Segment) -> str:
        return self.sequence[segment.start : segment.end]

    @property
    def anchors(self) -> list[Segment]:
        return [s for s in self.segments if s.anchor]

    @property
    def homology(self) -> list[Segment]:
        return [s for s in self.segments if s.is_homology]

    @property
    def core(self) -> tuple[int, int]:
        """Interval between the homology arms; the unit counted as one copy."""
        lo, hi = 0, self.length
        for seg in self.segments:
            if seg.role == HOMOLOGY_5:
                lo = max(lo, seg.end)
            elif seg.role == HOMOLOGY_3:
                hi = min(hi, seg.start)
        if hi <= lo:
            raise PipelineError("Homology arms leave no construct core between them")
        return lo, hi


def open_text(path: str | Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf8")
    return open(path, encoding="utf8")


def read_fasta(path: str | Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = None
    chunks: list[str] = []
    with open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks)))
                name = line[1:].split()[0] if line[1:].split() else "construct"
                chunks = []
            elif line:
                if name is None:
                    raise PipelineError(f"{path} is not a FASTA file")
                chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks)))
    return records


def read_single_sequence(path: str | Path) -> tuple[str, str]:
    records = read_fasta(path)
    if len(records) != 1:
        raise PipelineError(
            f"{path} must contain exactly one sequence (found {len(records)})"
        )
    return records[0]


def load_construct(fasta: str | Path, segments_path: str | Path) -> Construct:
    name, sequence = read_single_sequence(fasta)
    rows = read_tsv(Path(segments_path))
    if not rows:
        raise PipelineError(f"{segments_path} has no segments")
    absent = [c for c in SEGMENT_COLUMNS if c not in rows[0]]
    if absent:
        raise PipelineError(
            f"{segments_path} is missing column(s): {', '.join(absent)}"
        )

    segments: list[Segment] = []
    for row in rows:
        try:
            start = int(row["start"]) - 1
            end = int(row["end"])
        except ValueError as exc:
            raise PipelineError(f"Bad coordinates for {row['name']}") from exc
        if start < 0 or end > len(sequence) or end <= start:
            raise PipelineError(
                f"Segment {row['name']} ({row['start']}-{row['end']}) lies outside "
                f"the {len(sequence)} bp construct"
            )
        if row["role"] not in ROLES:
            raise PipelineError(
                f"Segment {row['name']}: role must be one of {sorted(ROLES)}"
            )
        flag = row["anchor"].strip().lower()
        if flag not in ("yes", "no"):
            raise PipelineError(f"Segment {row['name']}: anchor must be yes or no")
        segments.append(Segment(row["name"], start, end, row["role"], flag == "yes"))

    segments.sort(key=lambda s: s.start)
    for left, right in zip(segments, segments[1:]):
        if right.start < left.end:
            raise PipelineError(f"Segments {left.name} and {right.name} overlap")
    names = [s.name for s in segments]
    if len(set(names)) != len(names):
        raise PipelineError("Segment names must be unique")
    for role in (HOMOLOGY_5, HOMOLOGY_3):
        if sum(s.role == role for s in segments) > 1:
            raise PipelineError(f"Only one {role} segment is allowed")

    construct = Construct(name, len(sequence), tuple(segments), sequence.upper())
    if not construct.anchors:
        raise PipelineError(
            f"{segments_path} marks no anchor. Run detect-anchor or set anchor=yes "
            "on a segment with no similarity to the genome."
        )
    for anchor in construct.anchors:
        if anchor.is_homology:
            raise PipelineError(
                f"Segment {anchor.name} cannot be both a homology arm and an anchor"
            )
    _ = construct.core
    return construct
