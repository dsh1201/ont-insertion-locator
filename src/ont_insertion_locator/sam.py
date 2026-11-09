"""SAM parsing with coordinates expressed on the original read orientation.

SAM stores reverse-strand reads reverse-complemented, so every query coordinate
is converted back here. All later stages can then compare genome and construct
alignments of one read directly.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")

FLAG_UNMAPPED = 0x4
FLAG_REVERSE = 0x10
FLAG_SECONDARY = 0x100
FLAG_SUPPLEMENTARY = 0x800


@dataclass
class Alignment:
    """One alignment. `qstart`/`qend` are 0-based, half-open, on the original read."""

    qname: str
    qlen: int
    rname: str
    rstart: int
    rend: int
    qstart: int
    qend: int
    strand: str
    mapq: int
    identity: float
    secondary: bool
    # (operation, length) in SAM order, without clipping.
    ops: list[tuple[str, int]] = field(default_factory=list)
    # Query offset of the first aligned base, in SAM (stored) orientation.
    sam_qstart: int = 0

    @property
    def qlength(self) -> int:
        return self.qend - self.qstart

    def _to_sam(self, q: int) -> int:
        return self.qlen - q if self.strand == "-" else q

    def query_to_ref(self, q: int) -> int:
        """Reference coordinate of the boundary at read position `q`.

        `q` is a boundary (between bases) on the original read. The result is
        the matching boundary on the reference and is clamped to the alignment.
        """
        target = self._to_sam(q)
        qpos = self.sam_qstart
        rpos = self.rstart
        if target <= qpos:
            return rpos
        for op, length in self.ops:
            if op in "M=X":
                if target <= qpos + length:
                    return rpos + (target - qpos)
                qpos += length
                rpos += length
            elif op == "I":
                if target <= qpos + length:
                    return rpos
                qpos += length
            elif op in "DN":
                rpos += length
        return rpos

    def ref_to_query(self, r: int) -> int:
        """Boundary on the original read matching reference boundary `r`."""
        qpos = self.sam_qstart
        rpos = self.rstart
        result = qpos
        if r > rpos:
            for op, length in self.ops:
                if op in "M=X":
                    if r <= rpos + length:
                        result = qpos + (r - rpos)
                        break
                    qpos += length
                    rpos += length
                elif op == "I":
                    qpos += length
                elif op in "DN":
                    if r <= rpos + length:
                        result = qpos
                        break
                    rpos += length
            else:
                result = qpos
        return self.qlen - result if self.strand == "-" else result

    def clipped(self, new_qstart: int, new_qend: int) -> "Alignment | None":
        """Return this alignment restricted to a read interval, or None if empty."""
        qs = max(self.qstart, new_qstart)
        qe = min(self.qend, new_qend)
        if qe <= qs:
            return None
        a = self.query_to_ref(qs)
        b = self.query_to_ref(qe)
        rs, re_ = (a, b) if self.strand == "+" else (b, a)
        if re_ <= rs:
            return None
        sam_lo = self._to_sam(qe) if self.strand == "-" else qs
        sam_hi = self._to_sam(qs) if self.strand == "-" else qe
        return Alignment(
            qname=self.qname,
            qlen=self.qlen,
            rname=self.rname,
            rstart=rs,
            rend=re_,
            qstart=qs,
            qend=qe,
            strand=self.strand,
            mapq=self.mapq,
            identity=self.identity,
            secondary=self.secondary,
            ops=_slice_ops(self.ops, self.sam_qstart, sam_lo, sam_hi),
            sam_qstart=sam_lo,
        )

    def split_at_insertions(self, min_length: int) -> list["Alignment"]:
        """Split at CIGAR insertions of at least `min_length`.

        A read carrying a short construct can align across it as one record
        with a long `I` operation; those bases are not reference sequence.
        """
        cuts: list[tuple[int, int]] = []
        qpos = self.sam_qstart
        for op, length in self.ops:
            if op in "M=XI":
                if op == "I" and length >= min_length:
                    cuts.append((qpos, qpos + length))
                qpos += length
        if not cuts:
            return [self]
        pieces = []
        lo = self.sam_qstart
        sam_end = qpos
        for start, end in cuts + [(sam_end, sam_end)]:
            pieces.append((lo, start))
            lo = end
        out = []
        for lo, hi in pieces:
            if hi <= lo:
                continue
            a, b = (self.qlen - hi, self.qlen - lo) if self.strand == "-" else (lo, hi)
            part = self.clipped(a, b)
            if part is not None:
                out.append(part)
        return out


def _slice_ops(
    ops: list[tuple[str, int]], start: int, lo: int, hi: int
) -> list[tuple[str, int]]:
    """Keep the part of `ops` covering stored-query interval [lo, hi)."""
    out: list[tuple[str, int]] = []
    qpos = start
    for op, length in ops:
        if op in "M=XI":
            a = max(qpos, lo)
            b = min(qpos + length, hi)
            if b > a:
                out.append((op, b - a))
            qpos += length
        elif op in "DN" and lo < qpos < hi:
            out.append((op, length))
    return out


def parse_sam_line(line: str) -> Alignment | None:
    """Parse one SAM record; returns None for headers and unmapped records."""
    if not line or line.startswith("@"):
        return None
    f = line.rstrip("\n").split("\t")
    flag = int(f[1])
    if flag & FLAG_UNMAPPED or f[5] == "*":
        return None

    leading = trailing = 0
    ops: list[tuple[str, int]] = []
    tokens = [(m.group(2), int(m.group(1))) for m in CIGAR_RE.finditer(f[5])]
    while tokens and tokens[0][0] in "SH":
        leading += tokens.pop(0)[1]
    while tokens and tokens[-1][0] in "SH":
        trailing += tokens.pop()[1]

    aligned_query = ref_length = alignment_columns = 0
    for op, length in tokens:
        if op in "M=X":
            aligned_query += length
            ref_length += length
            alignment_columns += length
            ops.append((op, length))
        elif op == "I":
            aligned_query += length
            alignment_columns += length
            ops.append((op, length))
        elif op in "DN":
            ref_length += length
            alignment_columns += length
            ops.append((op, length))

    nm = None
    for tag in f[11:]:
        if tag.startswith("NM:i:"):
            nm = int(tag[5:])
            break
    identity = (
        1.0 - nm / alignment_columns if nm is not None and alignment_columns else 0.0
    )

    qlen = leading + aligned_query + trailing
    strand = "-" if flag & FLAG_REVERSE else "+"
    if strand == "+":
        qstart, qend = leading, leading + aligned_query
    else:
        qstart, qend = trailing, trailing + aligned_query

    rstart = int(f[3]) - 1
    return Alignment(
        qname=f[0],
        qlen=qlen,
        rname=f[2],
        rstart=rstart,
        rend=rstart + ref_length,
        qstart=qstart,
        qend=qend,
        strand=strand,
        mapq=int(f[4]),
        identity=identity,
        secondary=bool(flag & FLAG_SECONDARY),
        ops=ops,
        sam_qstart=leading,
    )


def parse_header_contigs(lines) -> dict[str, int]:
    """Read contig lengths from SAM header lines."""
    contigs: dict[str, int] = {}
    for line in lines:
        if not line.startswith("@"):
            break
        if line.startswith("@SQ"):
            name = length = None
            for field_ in line.rstrip("\n").split("\t")[1:]:
                if field_.startswith("SN:"):
                    name = field_[3:]
                elif field_.startswith("LN:"):
                    length = int(field_[3:])
            if name is not None and length is not None:
                contigs[name] = length
    return contigs
