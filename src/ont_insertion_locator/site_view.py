"""Place a site's reads on the genome, ready to draw.

A site figure has up to three panels side by side: the genome left of the
insertion, the insert, and the genome right of it. Genome flanks sit at their
real positions. The construct has no genome coordinate, so each read's insert
is laid out in its own bp: from the left junction when the read has a left
flank, otherwise ending at the right junction. Each read is first turned to
the genome's forward strand, so a feature points the way that segment lies
relative to the genome, and reads of one allele point the same way.

The three panels share one bp scale, so a kilobase is equally wide wherever
it is drawn.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .blocks import CONSTRUCT, GENOME, Block
from .junctions import Layout

LEFT = "left"
INSERT = "insert"
RIGHT = "right"

# Kinds of piece drawn on a row.
FLANK = "flank"
FEATURE = "feature"
# Genome sequence that is not one of the read's two flanks: a fragment of this
# locus caught between construct copies, or sequence from another locus.
OTHER_GENOME = "other_genome"


@dataclass
class Window:
    """The stretch of a contig one genome panel shows, as base boundaries."""

    contig: str
    start: int
    end: int


@dataclass
class Piece:
    """One thing drawn on a row, in its panel's x coordinates."""

    panel: str
    start: float
    end: float
    kind: str
    # Features only: "+" when the segment runs along the genome's forward strand.
    direction: str = "+"
    feature: dict | None = None
    # Other genome only: where that sequence comes from.
    label: str = ""
    # Flanks only: the read carries on past the window's outer edge.
    clipped: bool = False


@dataclass
class Row:
    """One read as drawn."""

    read: str
    group: tuple[int, ...]
    flipped: bool
    pieces: list[Piece] = field(default_factory=list)
    # (panel, start, end): a thin line under the read wherever it runs, so
    # sequence neither reference claimed, and deletions, show as line alone.
    backbones: list[tuple[str, float, float]] = field(default_factory=list)
    junctions: list[tuple[str, float]] = field(default_factory=list)


@dataclass
class SiteView:
    """Everything the site figure places, and the panels it needs."""

    windows: dict[str, Window]
    insert_width: float
    rows: list[Row]
    hidden: int
    # (panel, x, breakpoint_id) for each breakpoint's guide line.
    guides: list[tuple[str, float, int]]
    # Breakpoints of this site that lie outside every window, so have no guide.
    apart: list[dict] = field(default_factory=list)

    @property
    def panels(self) -> list[str]:
        return [p for p in (LEFT, INSERT, RIGHT) if p == INSERT or p in self.windows]

    def limits(self, panel: str) -> tuple[float, float]:
        if panel == INSERT:
            return 0.0, self.insert_width
        window = self.windows[panel]
        return float(window.start), float(window.end)


def _core(side_rows: list[dict], flank: int) -> list[dict]:
    """The best-supported run of one side's breakpoints that fit one panel.

    Breakpoints joined into a site by a shared read can lie megabases apart,
    when a chimeric read links two loci. A window spanning both would squeeze
    the real site to nothing, so breakpoints more than `flank` from their
    neighbour start a new run, and the run with the most reads is kept.
    """
    ordered = sorted(side_rows, key=lambda r: int(r["pos"]))
    runs: list[list[dict]] = [[ordered[0]]]
    for row in ordered[1:]:
        if int(row["pos"]) - int(runs[-1][-1]["pos_max"]) > flank:
            runs.append([])
        runs[-1].append(row)
    return max(runs, key=lambda run: sum(int(r.get("n_reads") or 0) for r in run))


def site_windows(breakpoints: list[dict], flank: int) -> dict[str, Window]:
    """The genome shown each side: `flank` bp beyond that side's outermost breakpoint.

    A left breakpoint's position is the last genomic base before the construct,
    so its boundary is at `pos`; a right one's is its first base, at `pos - 1`.
    A side without breakpoints gets no panel. Where a side's breakpoints are
    far apart, only the best-supported run is shown (see `_core`).
    """
    pad = max(50, flank // 20)
    contig = str(breakpoints[0]["contig"])
    length = int(breakpoints[0].get("contig_length") or 0)
    windows: dict[str, Window] = {}
    lefts = [r for r in breakpoints if r["genome_side"] == "left"]
    rights = [r for r in breakpoints if r["genome_side"] == "right"]
    if lefts:
        lefts = _core(lefts, flank)
        end = max(int(r["pos_max"]) for r in lefts) + pad
        windows[LEFT] = Window(
            contig,
            max(0, min(int(r["pos_min"]) for r in lefts) - flank),
            min(end, length) if length else end,
        )
    if rights:
        rights = _core(rights, flank)
        end = max(int(r["pos_max"]) - 1 for r in rights) + flank
        windows[RIGHT] = Window(
            contig,
            max(0, min(int(r["pos_min"]) - 1 for r in rights) - pad),
            min(end, length) if length else end,
        )
    return windows


def _group(summary: dict, breakpoints: dict[int, dict]) -> tuple[int, ...]:
    """This site's breakpoints the read supports, in genome order."""
    ids = {
        int(text)
        for text in str(summary.get("breakpoint_ids") or "").split(";")
        if text.strip().isdigit() and int(text) in breakpoints
    }
    return tuple(
        sorted(
            ids,
            key=lambda i: (
                int(breakpoints[i]["pos"]),
                breakpoints[i]["genome_side"] != "left",
            ),
        )
    )


def order_reads(
    layouts: list[Layout], summaries: dict[str, dict], breakpoints: list[dict]
) -> list[tuple[Layout, tuple[int, ...]]]:
    """Reads grouped by the breakpoints they support, so each allele sits together.

    Groups with more reads crossing the whole insertion come first, then larger
    groups. Within a group, reads spanning the insertion lead, then those
    showing more construct copies.
    """
    by_id = {int(r["breakpoint_id"]): r for r in breakpoints}
    grouped: dict[tuple[int, ...], list[Layout]] = {}
    for layout in layouts:
        grouped.setdefault(_group(summaries.get(layout.read, {}), by_id), []).append(
            layout
        )

    def spans(layout: Layout) -> bool:
        return summaries.get(layout.read, {}).get("spans_insertion") == "yes"

    def copies(layout: Layout) -> float:
        return float(summaries.get(layout.read, {}).get("n_units") or 0)

    def group_key(item: tuple[tuple[int, ...], list[Layout]]):
        group, members = item
        first = int(by_id[group[0]]["pos"]) if group else 0
        return (-sum(spans(l) for l in members), -len(members), first, group)

    out: list[tuple[Layout, tuple[int, ...]]] = []
    for group, members in sorted(grouped.items(), key=group_key):
        members.sort(key=lambda l: (not spans(l), -copies(l), l.read))
        out.extend((layout, group) for layout in members)
    return out


@dataclass
class _Draft:
    """One read turned to the genome's forward strand, before the insert is placed."""

    layout: Layout
    group: tuple[int, ...]
    flipped: bool
    # Genome blocks drawn in each flank panel, innermost first: the run of this
    # locus continuing outward from the construct.
    left: list[Block] = field(default_factory=list)
    right: list[Block] = field(default_factory=list)
    # Whether the read carries on beyond what each flank panel draws.
    left_clipped: bool = False
    right_clipped: bool = False
    # The insert's span on the turned read: after the left flank, before the right.
    lo: int = 0
    hi: int = 0

    @property
    def anchored_right(self) -> bool:
        return not self.left and bool(self.right)

    @property
    def extent(self) -> int:
        return max(self.hi - self.lo, 0)

    def turn(self, start: int, end: int) -> tuple[int, int]:
        """Read coordinates on the genome's forward strand."""
        if self.flipped:
            return self.layout.length - end, self.layout.length - start
        return start, end


def _strand(layout: Layout, windows: dict[str, Window]) -> str:
    """The genome strand of the read's longest stretch of this locus."""
    if not windows:
        return "+"
    contig = next(iter(windows.values())).contig
    lo = min(w.start for w in windows.values())
    hi = max(w.end for w in windows.values())
    local = [
        b
        for b in layout.blocks
        if b.kind == GENOME
        and b.aln.rname == contig
        and b.aln.rstart < hi
        and b.aln.rend > lo
    ]
    if not local:
        return "+"
    return max(local, key=lambda b: b.aln.qlength).aln.strand


def _same_locus(block: Block, window: Window, strand: str) -> bool:
    return (
        block.kind == GENOME
        and block.aln.rname == window.contig
        and block.aln.strand == strand
    )


def _flank(
    run: list[Block], window: Window | None, strand: str, side: str
) -> tuple[list[Block], bool]:
    """The genome blocks one flank panel draws, and whether the read goes on past them.

    `run` is the read outward from the construct, nearest block first. The
    nearest must be this locus with its junction inside the window; blocks
    further out are drawn while they stay on this locus and inside it. A long
    flank often comes in several blocks, split where the read differs from the
    reference.
    """
    if not run or window is None or not _same_locus(run[0], window, strand):
        return [], False
    facing = run[0].aln.rend if side == LEFT else run[0].aln.rstart
    if not window.start <= facing <= window.end:
        return [], False
    drawn = [run[0]]
    for block in run[1:]:
        inside = block.aln.rend > window.start and block.aln.rstart < window.end
        if not (_same_locus(block, window, strand) and inside):
            return drawn, True
        drawn.append(block)
    outer = drawn[-1].aln
    clipped = outer.rstart < window.start if side == LEFT else outer.rend > window.end
    return drawn, clipped


def _draft(layout: Layout, group: tuple[int, ...], windows: dict[str, Window]) -> _Draft:
    strand = _strand(layout, windows)
    draft = _Draft(layout, group, strand == "-", hi=layout.length)
    blocks = sorted(layout.blocks, key=lambda b: draft.turn(b.start, b.end))
    kinds = [b.kind for b in blocks]
    if CONSTRUCT not in kinds:
        return draft
    first = kinds.index(CONSTRUCT)
    last = len(kinds) - 1 - kinds[::-1].index(CONSTRUCT)
    draft.left, draft.left_clipped = _flank(
        blocks[:first][::-1], windows.get(LEFT), strand, LEFT
    )
    draft.right, draft.right_clipped = _flank(
        blocks[last + 1 :], windows.get(RIGHT), strand, RIGHT
    )
    if draft.left:
        draft.lo = draft.turn(draft.left[0].start, draft.left[0].end)[1]
    if draft.right:
        draft.hi = draft.turn(draft.right[0].start, draft.right[0].end)[0]
    return draft


def _junction_edge(junction: dict) -> int:
    """Where on the read the genome stretch of a junction meets the construct.

    A junction records the end of whichever block comes first on the read; the
    genome came first exactly when a left junction aligned forward, or a right
    one in reverse.
    """
    genome_first = (junction["genome_side"] == "left") == (
        junction["genome_strand"] == "+"
    )
    if genome_first:
        return junction["read_position"]
    return junction["read_position"] + junction["read_gap"]


def _row(draft: _Draft, width: float, windows: dict[str, Window]) -> Row:
    layout = draft.layout
    row = Row(layout.read, draft.group, draft.flipped)

    def to_insert(position: int) -> float:
        if draft.anchored_right:
            return width - (draft.hi - position)
        return position - draft.lo

    for panel, flank, clipped in (
        (LEFT, draft.left, draft.left_clipped),
        (RIGHT, draft.right, draft.right_clipped),
    ):
        if not flank:
            continue
        window = windows[panel]
        pieces = [
            Piece(panel, max(b.aln.rstart, window.start), min(b.aln.rend, window.end), FLANK)
            for b in flank
        ]
        pieces[-1].clipped = clipped
        row.pieces.extend(pieces)
        if len(pieces) > 1:
            row.backbones.append(
                (panel, min(p.start for p in pieces), max(p.end for p in pieces))
            )

    flanks = {id(b) for b in draft.left + draft.right}
    for block in layout.blocks:
        if block.kind != GENOME or id(block) in flanks:
            continue
        start, end = draft.turn(block.start, block.end)
        if end <= draft.lo or start >= draft.hi:
            continue  # beyond a flank: the read has moved on from this site
        row.pieces.append(
            Piece(
                INSERT,
                to_insert(max(start, draft.lo)),
                to_insert(min(end, draft.hi)),
                OTHER_GENOME,
                label=f"{block.aln.rname}:{block.aln.rstart + 1:,}",
            )
        )

    for feature in layout.features:
        if not feature["kept"]:
            continue
        start, end = draft.turn(feature["qstart"], feature["qend"])
        direction = feature["strand"]
        if draft.flipped:
            direction = "-" if direction == "+" else "+"
        row.pieces.append(
            Piece(INSERT, to_insert(start), to_insert(end), FEATURE,
                  direction=direction, feature=feature)
        )

    if draft.extent > 0:
        row.backbones.append((INSERT, to_insert(draft.lo), to_insert(draft.hi)))

    for junction in layout.junctions:
        edge = _junction_edge(junction)
        if draft.flipped:
            edge = layout.length - edge
        if draft.left and edge == draft.lo:
            row.junctions.append((LEFT, float(draft.left[0].aln.rend)))
        elif draft.right and edge == draft.hi:
            row.junctions.append((RIGHT, float(draft.right[0].aln.rstart)))
        elif draft.lo <= edge <= draft.hi:
            row.junctions.append((INSERT, to_insert(edge)))
    return row


def build_site_view(
    breakpoints: list[dict],
    layouts: list[Layout],
    summaries: dict[str, dict],
    flank: int,
    limit: int,
) -> SiteView:
    """Lay out one site's reads: grouped, turned to the genome, and placed."""
    windows = site_windows(breakpoints, flank)
    ordered = order_reads(layouts, summaries, breakpoints)
    shown = ordered[:limit]
    drafts = [_draft(layout, group, windows) for layout, group in shown]
    width = float(max([d.extent for d in drafts] + [1]))
    rows = [_row(draft, width, windows) for draft in drafts]

    guides: list[tuple[str, float, int]] = []
    apart: list[dict] = []
    for bp in breakpoints:
        side = LEFT if bp["genome_side"] == "left" else RIGHT
        x = int(bp["pos"]) if side == LEFT else int(bp["pos"]) - 1
        window = windows.get(side)
        if window is None or not window.start <= x <= window.end:
            apart.append(bp)
            continue
        guides.append((side, float(x), int(bp["breakpoint_id"])))
    return SiteView(windows, width, rows, len(ordered) - len(shown), guides, apart)
