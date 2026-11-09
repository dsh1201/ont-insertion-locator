"""Figures: the read-level structure at each site, and a site overview.

Each site gets one figure whose upper panel stacks the supporting reads as
feature maps, in read coordinates, with the genome flanks drawn in grey and
the construct segments as arrows pointing the way they are inserted. The lower
panel counts how many construct copies each read showed.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Patch, Rectangle
from matplotlib.ticker import MaxNLocator

from .blocks import CONSTRUCT, GENOME
from .construct import HOMOLOGY_3, HOMOLOGY_5, Construct
from .junctions import Layout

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


def plot_site(
    site_id: int,
    rows: list[dict],
    layouts: list[Layout],
    reads: list[dict],
    construct: Construct,
    config: dict,
    path: Path,
) -> None:
    """Draw one site: stacked read maps plus the copy-number tally."""
    limit = config["plot"]["max_reads"]
    by_read = {r["read"]: r for r in reads}
    ordered = sorted(
        layouts,
        key=lambda l: (
            by_read.get(l.read, {}).get("spans_insertion") != "yes",
            -float(by_read.get(l.read, {}).get("n_units") or 0),
            l.read,
        ),
    )
    shown = ordered[:limit]
    hidden = len(ordered) - len(shown)

    rows_height = max(0.36 * max(len(shown), 1), 1.6)
    figure, (top, bottom) = plt.subplots(
        2,
        1,
        figsize=(11.5, rows_height + 3.0),
        gridspec_kw={
            "height_ratios": [rows_height, 1.15],
            # hspace is a fraction of the mean axes height, so it is scaled
            # back as the read panel grows; otherwise tall figures gape.
            "hspace": min(0.6, 1.1 / rows_height),
        },
        facecolor=SURFACE,
    )

    used_roles: set[str] = set()
    labels: list[tuple[float, float, str]] = []
    for index, layout in enumerate(shown):
        y = len(shown) - index
        for block in layout.blocks:
            if block.kind != GENOME:
                continue
            top.add_patch(
                Rectangle(
                    (block.start, y - ROW_HEIGHT / 2),
                    max(block.end - block.start, 1),
                    ROW_HEIGHT,
                    facecolor=GENOME_COLOR,
                    edgecolor=SURFACE,
                    linewidth=1.0,
                )
            )
        for feature in layout.features:
            if not feature["kept"]:
                continue
            role = _role_of(feature)
            used_roles.add(role)
            _arrow(
                top,
                y,
                feature["qstart"],
                feature["qend"],
                feature["strand"],
                ROLE_COLOR[role],
            )
            # The palette's lighter slots sit below 3:1 on this surface, so the
            # top row carries visible names as well as the legend.
            if index == 0 and feature["qend"] - feature["qstart"] > 600:
                labels.append(
                    ((feature["qstart"] + feature["qend"]) / 2, y, feature["name"])
                )
        for junction in layout.junctions:
            top.plot(
                [junction["read_position"]],
                [y + ROW_HEIGHT * 0.95],
                marker="v",
                markersize=5,
                color=INK,
                clip_on=False,
            )
        summary = by_read.get(layout.read, {})
        top.text(
            layout.length + 350,
            y,
            f"{summary.get('n_units_text', '')} x",
            va="center",
            ha="left",
            fontsize=8,
            color=INK_SECOND,
        )

    if shown:
        widest = max(l.length for l in shown)
        top.set_xlim(-widest * 0.01, widest * 1.10)
        top.set_ylim(0.3, len(shown) + 1.1)
        _place_labels(top, labels, widest)
    top.set_yticks([])
    top.set_xlabel("position along read (bp)", fontsize=9, color=INK_SECOND)
    top.xaxis.grid(True, color=GRID, linewidth=1.0)
    top.set_axisbelow(True)
    _style(top)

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
    top.annotate(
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
        f"{len(ordered)} supporting read(s)"
        + (f", {hidden} not drawn" if hidden else "")
        + f"  |  construct {construct.length:,} bp"
    )
    note = primary.get("flags")
    if note:
        subtitle += f"  |  flags: {note}"
    top.set_title(subtitle, loc="left", fontsize=9, color=INK_SECOND, pad=22)

    handles = [
        Patch(facecolor=GENOME_COLOR, edgecolor=SURFACE, label="genome flank")
    ] + [
        Patch(facecolor=ROLE_COLOR[role], edgecolor=SURFACE, label=role)
        for role in ROLE_COLOR
        if role in used_roles
    ]
    top.legend(
        handles=handles,
        loc="lower left",
        bbox_to_anchor=(0, 1.0),
        ncols=min(len(handles), 6),
        frameon=False,
        fontsize=8.5,
        labelcolor=INK_SECOND,
        handlelength=1.1,
        columnspacing=1.3,
    )

    _copy_panel(bottom, [by_read.get(l.read, {}) for l in ordered])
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
