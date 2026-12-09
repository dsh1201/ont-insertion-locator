"""Figures: the reads at each site on the genome, and a site overview.

Each site gets one figure whose upper panels stack the supporting reads on the
genome's forward strand: the left genome flank and right genome flank at their
real positions, and between them the insert, drawn in its own bp since the
construct has no genome coordinate. Construct segments are arrows pointing the
way they lie relative to the genome. The lower panel counts how many construct
copies each read showed.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Patch, Rectangle
from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator
from matplotlib.transforms import blended_transform_factory

from .construct import HOMOLOGY_3, HOMOLOGY_5, Construct
from .junctions import Layout
from .site_view import (
    FEATURE,
    FLANK,
    INSERT,
    LEFT,
    OTHER_GENOME,
    RIGHT,
    SiteView,
    build_site_view,
)

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_SECOND = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"

# Categorical slots 1-5 of the validated palette, assigned by role.
ROLE_COLOR = {
    "anchor": "#2a78d6",
    HOMOLOGY_5: "#eb6834",
    "payload": "#1baf7a",
    HOMOLOGY_3: "#eda100",
    "other": "#e87ba4",
}
GENOME_COLOR = MUTED
ROW_HEIGHT = 0.46
FIGURE_WIDTH = 11.5


def _role_of(feature: dict) -> str:
    if feature["anchor"]:
        return "anchor"
    return feature["role"] if feature["role"] in ROLE_COLOR else "other"


def _style(ax) -> None:
    ax.set_facecolor(SURFACE)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
        ax.spines[side].set_linewidth(1.0)
    ax.tick_params(colors=MUTED, labelsize=8, length=3, width=1.0)
    for label in ax.get_xticklabels() + ax.get_yticklabels():
        label.set_color(INK_SECOND)


def _arrow(ax, y: float, start: int, end: int, strand: str, color: str) -> None:
    """One feature as an arrow, 2px of surface kept between neighbours."""
    width = max(end - start, 1)
    head = min(width * 0.35, 450)
    if strand == "-":
        start, end = end, start
        head = -head
    ax.add_patch(
        FancyArrow(
            start,
            y,
            end - start,
            0,
            width=ROW_HEIGHT,
            head_width=ROW_HEIGHT,
            head_length=abs(head),
            length_includes_head=True,
            facecolor=color,
            edgecolor=SURFACE,
            linewidth=1.0,
            joinstyle="miter",
        )
    )


def _place_labels(ax, labels: list[tuple[float, float, str]], span: int) -> None:
    """Write feature names above the top read, dropping any that would collide.

    Two tiers are tried before a name is dropped, so neighbouring features
    stay legible instead of printing over each other.
    """
    tiers: list[list[tuple[float, float]]] = [[], []]
    for centre, y, name in sorted(labels):
        half = len(name) * span * 0.0042
        start, end = centre - half, centre + half
        for tier, placed in enumerate(tiers):
            if any(start < right and left < end for left, right in placed):
                continue
            placed.append((start, end))
            ax.text(
                centre,
                y + ROW_HEIGHT * (1.2 + 1.1 * tier),
                name,
                ha="center",
                va="bottom",
                fontsize=7.5,
                color=INK_SECOND,
            )
            break


def _ticks(lo: float, hi: float, inches: float, inset: bool) -> list[float]:
    """Round tick positions spaced at least one label apart in `inches` of axis.

    The genome panels can be narrow while their labels are long, so the step
    comes from the label width rather than a fixed number of bins. With
    `inset`, ticks keep half a label clear of the panel edges, where the
    neighbouring panel's labels sit.
    """
    span = max(hi - lo, 1.0)
    label = len(f"{int(hi):,}") * 0.06 + 0.25
    margin = (label / 2) / inches * span if inset else 0.0
    for power in range(0, 10):
        for multiple in (1, 2, 5):
            step = multiple * 10**power
            if step / span * inches < label:
                continue
            first = -(-int(lo + margin) // step) * step
            ticks = list(range(first, int(hi - margin) + 1, step))
            if ticks:
                return [float(t) for t in ticks]
    return [float(round((lo + hi) / 2))]


def _merged_guides(view: SiteView, panel: str, total: float) -> list[tuple[float, str]]:
    """Breakpoint guide labels for one panel, joining those that would overlap.

    `total` is the bp shown across all panels, which share one scale, so it
    turns a label's character count into the bp its text covers.
    """
    char = total * 0.0065
    clusters: list[list[tuple[float, str]]] = []
    for _, x, ident in sorted(g for g in view.guides if g[0] == panel):
        if clusters:
            current = clusters[-1]
            centre = sum(p for p, _ in current) / len(current)
            text = "/".join(i for _, i in current)
            if x - centre < (len(text) + len(str(ident)) + 1) / 2 * char:
                current.append((x, str(ident)))
                continue
        clusters.append([(x, str(ident))])
    return [
        (sum(p for p, _ in c) / len(c), "/".join(i for _, i in c)) for c in clusters
    ]


def _break_marks(ax, sides: tuple[str, ...]) -> None:
    """Slanted ticks where the x axis is broken between panels."""
    for side in sides:
        ax.plot(
            [0 if side == "left" else 1],
            [0],
            transform=ax.transAxes,
            marker=[(-1, -1.6), (1, 1.6)],
            markersize=7,
            linestyle="none",
            color=AXIS,
            markeredgecolor=AXIS,
            markeredgewidth=1.0,
            clip_on=False,
        )


def _draw_row(
    axes: dict, y: float, row, used: set[str], char: float
) -> list[tuple[float, float, str]]:
    """One read across the panels; returns its feature names for labelling.

    `char` is the bp one character of small text covers on the shared scale,
    used to keep the locus labels on a row from printing over each other.
    """
    names: list[tuple[float, float, str]] = []
    for panel, start, end in row.backbones:
        axes[panel].plot(
            [start, end],
            [y, y],
            color=MUTED,
            linewidth=0.8,
            solid_capstyle="butt",
            zorder=0.6,
        )
    placed: list[tuple[float, float]] = []
    others = sorted(
        (p for p in row.pieces if p.kind == OTHER_GENOME),
        key=lambda p: p.start - p.end,
    )
    for piece in others:
        centre = (piece.start + piece.end) / 2
        half = len(piece.label) * char / 2
        if any(centre - half < right and left < centre + half for left, right in placed):
            continue
        placed.append((centre - half, centre + half))
        axes[INSERT].text(
            centre,
            y + ROW_HEIGHT * 0.6,
            piece.label,
            ha="center",
            va="bottom",
            fontsize=6,
            color=INK_SECOND,
        )
    for piece in row.pieces:
        ax = axes[piece.panel]
        if piece.kind == FLANK:
            ax.add_patch(
                Rectangle(
                    (piece.start, y - ROW_HEIGHT / 2),
                    max(piece.end - piece.start, 1),
                    ROW_HEIGHT,
                    facecolor=GENOME_COLOR,
                    edgecolor=SURFACE,
                    linewidth=1.0,
                )
            )
            if piece.clipped:
                # A notch at the window edge: the read carries on beyond it.
                lo, hi = ax.get_xlim()
                edge = piece.start if piece.panel == LEFT else piece.end
                inward = (hi - lo) * 0.012 * (1 if piece.panel == LEFT else -1)
                ax.plot(
                    [edge + inward],
                    [y],
                    marker="<" if piece.panel == LEFT else ">",
                    markersize=3.6,
                    color=SURFACE,
                    zorder=3,
                )
        elif piece.kind == OTHER_GENOME:
            used.add(OTHER_GENOME)
            ax.add_patch(
                Rectangle(
                    (piece.start, y - ROW_HEIGHT / 2),
                    max(piece.end - piece.start, 1),
                    ROW_HEIGHT,
                    facecolor=SURFACE,
                    edgecolor=GENOME_COLOR,
                    hatch="////",
                    linewidth=0.8,
                )
            )
        elif piece.kind == FEATURE:
            role = _role_of(piece.feature)
            used.add(role)
            _arrow(ax, y, piece.start, piece.end, piece.direction, ROLE_COLOR[role])
            if piece.end - piece.start > 600:
                names.append(((piece.start + piece.end) / 2, y, piece.feature["name"]))
    for panel, x in row.junctions:
        axes[panel].plot(
            [x],
            [y + ROW_HEIGHT * 0.95],
            marker="v",
            markersize=5,
            color=INK,
            clip_on=False,
        )
    return names


def plot_site(
    site_id: int,
    rows: list[dict],
    layouts: list[Layout],
    reads: list[dict],
    construct: Construct,
    config: dict,
    path: Path,
) -> None:
    """Draw one site: reads on the genome plus the copy-number tally."""
    by_read = {r["read"]: r for r in reads}
    view = build_site_view(
        rows, layouts, by_read, config["plot"]["flank"], config["plot"]["max_reads"]
    )
    panels = view.panels
    spans = [hi - lo for lo, hi in (view.limits(p) for p in panels)]
    total = sum(spans)
    count = len(view.rows)

    rows_height = max(0.36 * max(count, 1), 1.6)
    figure = plt.figure(figsize=(FIGURE_WIDTH, rows_height + 3.0), facecolor=SURFACE)
    grid = figure.add_gridspec(
        2,
        len(panels),
        # One bp scale across the panels: each is as wide as the bp it shows.
        width_ratios=spans,
        height_ratios=[rows_height, 1.15],
        # hspace is a fraction of the mean axes height, so it is scaled back
        # as the read panel grows; otherwise tall figures gape. It leaves room
        # for the genome panels' axis titles above the lower panel's legend.
        hspace=min(0.75, 1.6 / rows_height),
        wspace=0.035 * len(panels),
    )
    axes = {panel: figure.add_subplot(grid[0, i]) for i, panel in enumerate(panels)}
    bottom = figure.add_subplot(grid[1, :])
    first, last = axes[panels[0]], axes[panels[-1]]
    top_limit = count + 1.1
    for panel, ax in axes.items():
        ax.set_xlim(*view.limits(panel))
        ax.set_ylim(0.3, top_limit)

    used: set[str] = set()
    labels: list[tuple[float, float, str]] = []
    group_rows: dict[tuple[int, ...], list[float]] = {}
    previous = None
    for index, row in enumerate(view.rows):
        y = count - index
        names = _draw_row(axes, y, row, used, total * 0.0052)
        if index == 0:
            labels = names
        group_rows.setdefault(row.group, []).append(y)
        if previous is not None and row.group != previous:
            for ax in axes.values():
                ax.axhline(y + 0.5, color=GRID, linewidth=0.8, zorder=0)
        previous = row.group
        last.text(
            1.02,
            y,
            f"{by_read.get(row.read, {}).get('n_units_text', '')} x",
            transform=blended_transform_factory(last.transAxes, last.transData),
            va="center",
            ha="left",
            fontsize=8,
            color=INK_SECOND,
        )
    _place_labels(axes[INSERT], labels, total)

    for panel in (LEFT, RIGHT):
        if panel not in axes:
            continue
        for x, text in _merged_guides(view, panel, total):
            axes[panel].axvline(
                x, color=AXIS, linewidth=0.9, linestyle=(0, (2, 2)), zorder=0.5
            )
            axes[panel].text(
                x,
                top_limit - 0.08,
                text,
                ha="center",
                va="top",
                fontsize=7,
                color=INK_SECOND,
                bbox={"facecolor": SURFACE, "edgecolor": "none", "pad": 1.0},
            )

    contig = next(iter(view.windows.values())).contig if view.windows else ""
    for position, (panel, ax) in enumerate(axes.items()):
        _style(ax)
        ax.xaxis.grid(True, color=GRID, linewidth=1.0)
        ax.set_axisbelow(True)
        ax.xaxis.set_major_locator(
            FixedLocator(
                _ticks(
                    *ax.get_xlim(),
                    ax.get_position().width * FIGURE_WIDTH,
                    inset=panel != INSERT,
                )
            )
        )
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
        ax.set_xlabel(
            "insert (bp)" if panel == INSERT else f"{contig}: genome position (bp)",
            fontsize=9,
            color=INK_SECOND,
        )
        if ax is not first:
            ax.spines["left"].set_visible(False)
            ax.tick_params(axis="y", left=False, labelleft=False)
        breaks = tuple(
            side
            for side, shown in (("left", position > 0), ("right", position < len(axes) - 1))
            if shown
        )
        _break_marks(ax, breaks)

    # The y axis names each group of reads by the breakpoints they support.
    ticks = [(sum(ys) / len(ys), group) for group, ys in group_rows.items()]
    first.set_yticks([y for y, _ in ticks])
    first.set_yticklabels(
        ["bp " + " · ".join(str(i) for i in group) if group else "" for _, group in ticks],
        fontsize=7.5,
    )
    first.tick_params(axis="y", length=0)

    primary = rows[0]
    places = ", ".join(
        f"{r['contig']}:{r['pos']:,} ({r['genome_side']})" for r in rows[:3]
    )
    gene = primary.get("gene") or primary.get("nearest_gene") or ""
    heading = f"Site {site_id} - {places}"
    if gene:
        distance = primary.get("nearest_distance")
        heading += f"  |  {gene}" + (" (within gene)" if distance == 0 else "")
    # Anchored to the axes, not the figure, so the heading keeps the same
    # small distance above the legend however tall the read panel grows.
    first.annotate(
        heading,
        xy=(0, 1),
        xycoords="axes fraction",
        xytext=(0, 44),
        textcoords="offset points",
        ha="left",
        va="bottom",
        fontsize=12.5,
        color=INK,
        fontweight="semibold",
    )
    subtitle = (
        f"{len(view.rows) + view.hidden} supporting read(s)"
        + (f", {view.hidden} not drawn" if view.hidden else "")
        + f"  |  construct {construct.length:,} bp"
    )
    note = primary.get("flags")
    if note:
        subtitle += f"  |  flags: {note}"
    if view.apart:
        # Said out loud: a breakpoint left off the genome panels is not lost.
        subtitle += "  |  not on genome panels: " + ", ".join(
            f"bp {r['breakpoint_id']} ({r['contig']}:{int(r['pos']):,})"
            for r in view.apart
        )
    first.set_title(subtitle, loc="left", fontsize=9, color=INK_SECOND, pad=22)

    handles = [
        Patch(facecolor=GENOME_COLOR, edgecolor=SURFACE, label="genome flank")
    ] + [
        Patch(facecolor=ROLE_COLOR[role], edgecolor=SURFACE, label=role)
        for role in ROLE_COLOR
        if role in used
    ]
    if OTHER_GENOME in used:
        handles.append(
            Patch(
                facecolor=SURFACE,
                edgecolor=GENOME_COLOR,
                hatch="////",
                label="genome within insert",
            )
        )
    first.legend(
        handles=handles,
        loc="lower left",
        bbox_to_anchor=(0, 1.0),
        ncols=min(len(handles), 7),
        frameon=False,
        fontsize=8.5,
        labelcolor=INK_SECOND,
        handlelength=1.1,
        columnspacing=1.3,
    )

    _copy_panel(bottom, [by_read.get(l.read, {}) for l in layouts])
    figure.savefig(path, dpi=170, bbox_inches="tight", facecolor=SURFACE)
    plt.close(figure)


def _copy_panel(ax, summaries: list[dict]) -> None:
    """Copies per read: exact counts solid, lower bounds hatched."""
    counts: dict[tuple[int, bool], int] = {}
    for summary in summaries:
        if not summary:
            continue
        text = summary.get("n_units_text", "")
        exact = not text.startswith(">=")
        try:
            value = int(text.lstrip(">="))
        except ValueError:
            continue
        counts[(value, exact)] = counts.get((value, exact), 0) + 1

    _style(ax)
    ax.yaxis.grid(True, color=GRID, linewidth=1.0)
    ax.set_axisbelow(True)
    if not counts:
        ax.text(
            0.5,
            0.5,
            "no copy number resolved",
            transform=ax.transAxes,
            ha="center",
            color=MUTED,
            fontsize=9,
        )
        ax.set_yticks([])
        return

    values = sorted({value for value, _ in counts})
    both = any(not exact for _, exact in counts) and any(exact for _, exact in counts)
    width = 0.3 if both else 0.42
    for offset, exact in (((-width / 2, True), (width / 2, False)) if both else ((0, True), (0, False))):
        heights = [counts.get((value, exact), 0) for value in values]
        if not any(heights):
            continue
        ax.bar(
            [values.index(v) + offset for v in values],
            heights,
            width=width,
            facecolor=ROLE_COLOR["anchor"],
            edgecolor=SURFACE,
            linewidth=1.0,
            hatch="" if exact else "////",
            label="exact (read spans both junctions)" if exact else "lower bound",
        )
        for position, value in zip(
            [values.index(v) + offset for v in values], heights
        ):
            if value:
                ax.text(
                    position,
                    value,
                    str(value),
                    ha="center",
                    va="bottom",
                    fontsize=8,
                    color=INK_SECOND,
                )
    ax.set_xticks(range(len(values)))
    ax.set_xticklabels([str(v) for v in values])
    ax.set_xlim(-0.7, len(values) - 0.3)
    ax.set_ylim(0, max(counts.values()) * 1.3)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=4))
    ax.set_xlabel("construct copies observed on read", fontsize=9, color=INK_SECOND)
    ax.set_ylabel("reads", fontsize=9, color=INK_SECOND)
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(0, 1.0),
        ncols=2,
        frameon=False,
        fontsize=8.5,
        labelcolor=INK_SECOND,
        handlelength=1.1,
    )


def plot_overview(rows: list[dict], path: Path) -> None:
    """All sites on one chart: supporting reads, low-confidence ones hatched."""
    sites: dict[int, dict] = {}
    for row in rows:
        site = sites.setdefault(
            row["site_id"],
            {"reads": 0, "label": f"{row['contig']}:{row['pos']:,}", "flags": set()},
        )
        site["reads"] = max(site["reads"], row["n_reads"])
        if row["flags"]:
            site["flags"].update(row["flags"].split(";"))
        if row.get("gene"):
            site["label"] = f"{row['contig']}:{row['pos']:,} {row['gene'].split(',')[0]}"

    order = sorted(sites.items(), key=lambda item: (-item[1]["reads"], item[0]))
    figure, ax = plt.subplots(
        figsize=(9.5, 1.4 + 0.42 * max(len(order), 1)), facecolor=SURFACE
    )
    _style(ax)
    ax.xaxis.grid(True, color=GRID, linewidth=1.0)
    ax.set_axisbelow(True)

    labels = []
    for index, (site_id, site) in enumerate(order):
        solid = not site["flags"]
        ax.barh(
            index,
            site["reads"],
            height=0.58,
            facecolor=ROLE_COLOR["anchor"],
            edgecolor=SURFACE,
            linewidth=1.0,
            hatch="" if solid else "////",
        )
        caption = f"{site['reads']}"
        if site["flags"]:
            caption += f"  ({', '.join(sorted(site['flags']))})"
        ax.text(
            site["reads"],
            index,
            "  " + caption,
            va="center",
            fontsize=8.5,
            color=INK_SECOND,
        )
        labels.append(f"site {site_id}  {site['label']}")

    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(labels, fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("supporting reads", fontsize=9, color=INK_SECOND)
    ax.set_xlim(0, max([s["reads"] for _, s in order] + [1]) * 1.45)
    ax.set_title(
        "Insertion sites by read support",
        loc="left",
        fontsize=12,
        color=INK,
        fontweight="semibold",
        pad=10,
    )
    figure.savefig(path, dpi=170, bbox_inches="tight", facecolor=SURFACE)
    plt.close(figure)
