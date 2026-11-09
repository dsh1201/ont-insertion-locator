"""Read off the insertion's structure: the feature order and how many copies.

Only what a read shows is reported. A read that reaches genome on both sides
of the insertion gives an exact copy number; one that leaves at a read end
gives a lower bound, written as ">=N", because a tandem array longer than the
read cannot be resolved without assembly.
"""

from __future__ import annotations

from .blocks import CONSTRUCT, GENOME
from .construct import Construct
from .junctions import Layout

READ_COLUMNS = [
    "read",
    "sample",
    "read_length",
    "site_id",
    "breakpoint_ids",
    "spans_insertion",
    "n_units",
    "n_units_text",
    "unit_bp",
    "has_payload",
    "arrangement",
    "feature_string",
    "flags",
]


def _unit_span(construct: Construct) -> int:
    lo, hi = construct.core
    return hi - lo


def feature_string(layout: Layout) -> str:
    """The read's features in order, as `name+`/`name-`, genome blocks as `[genome]`."""
    items: list[tuple[int, str]] = [
        (b.start, "[genome]") for b in layout.blocks if b.kind == GENOME
    ]
    for feature in layout.features:
        if feature["kept"]:
            items.append((feature["qstart"], f"{feature['name']}{feature['strand']}"))
    return " ".join(text for _, text in sorted(items))


def arrangement(layout: Layout, copies: float) -> str:
    """How successive construct copies sit relative to each other.

    One copy is "single"; several in one direction are "head_to_tail"; a
    mixture of directions is "inverted", which is head-to-head or
    tail-to-tail depending on where the flip falls.
    """
    if copies < 1.5:
        return "single"
    strands = {f["strand"] for f in layout.features if f["kept"]}
    if not strands:
        strands = {b.aln.strand for b in layout.construct_blocks}
    return "inverted" if len(strands) > 1 else "head_to_tail"


def copy_number(layout: Layout, construct: Construct, config: dict) -> tuple[float, int]:
    """Copies of the construct core on this read, and construct bases covered."""
    lo, hi = construct.core
    covered = 0
    for block in layout.construct_blocks:
        aln = block.aln
        overlap = min(aln.rend, hi) - max(aln.rstart, lo)
        if overlap > 0:
            covered += overlap
    unit = _unit_span(construct)
    return covered / unit if unit else 0.0, covered


def _has_payload(layout: Layout) -> bool:
    """Whether this read carries payload sequence, not just the vector anchor.

    Vector backbone is often shared between the constructs of one project, so
    anchor-only reads mark a different construct that shares that backbone.
    """
    return any(f["kept"] and f["role"] == "payload" for f in layout.features)


def payload_reads(layouts: list[Layout]) -> set[str]:
    return {layout.read for layout in layouts if _has_payload(layout)}


def _continues_past_payload(layout: Layout, construct: Construct) -> bool:
    """Whether the read has enough sequence to have covered the whole payload.

    Projected from each construct alignment along the read. A read that ends
    first says nothing about the payload; one that carries on without it does.
    """
    payload = [s for s in construct.segments if s.role == "payload"]
    if not payload:
        return False
    lo, hi = min(s.start for s in payload), max(s.end for s in payload)
    for block in layout.construct_blocks:
        aln = block.aln
        after = layout.length - aln.qend
        before = aln.qstart
        ahead, behind = (after, before) if aln.strand == "+" else (before, after)
        if 0 < hi - aln.rend <= ahead or 0 < aln.rstart - lo <= behind:
            return True
    return False


def reads_past_payload(layouts: list[Layout], construct: Construct) -> set[str]:
    return {
        layout.read for layout in layouts if _continues_past_payload(layout, construct)
    }


def spans_insertion(layout: Layout) -> bool:
    """True when genome, construct and genome appear in that order on the read."""
    kinds = [b.kind for b in layout.blocks]
    for i in range(len(kinds) - 2):
        if kinds[i] == GENOME and kinds[i + 1] == CONSTRUCT:
            if GENOME in kinds[i + 2 :]:
                return True
    return False


def describe_read(
    layout: Layout,
    construct: Construct,
    config: dict,
    site_ids: dict[str, list[int]],
    breakpoint_ids: dict[str, list[int]],
) -> dict:
    """One row describing the structure seen on a single read."""
    options = config["structure"]
    copies, covered = copy_number(layout, construct, config)
    spanned = spans_insertion(layout)
    rounded = round(copies, 2)
    units = int(copies + (1 - options["complete_fraction"]))

    # Less than one whole unit present: the read carries part of the
    # construct, so "0 copies" would misread as "nothing here".
    text = "partial" if units < 1 else (f"{units}" if spanned else f">={units}")

    flags = []
    if not spanned:
        flags.append("partial_read")
    if layout.endogenous_only:
        flags.append("endogenous_match_only")
    if not layout.construct_blocks:
        flags.append("no_construct_block")

    sites = sorted(set(site_ids.get(layout.read, [])))
    return {
        "read": layout.read,
        "sample": config["sample"],
        "read_length": layout.length,
        "site_id": ";".join(str(s) for s in sites),
        "breakpoint_ids": ";".join(
            str(b) for b in sorted(set(breakpoint_ids.get(layout.read, [])))
        ),
        "spans_insertion": "yes" if spanned else "no",
        "n_units": rounded,
        "n_units_text": text,
        "unit_bp": covered,
        "has_payload": "yes" if _has_payload(layout) else "no",
        "arrangement": arrangement(layout, copies),
        "feature_string": feature_string(layout),
        "flags": ";".join(flags),
    }


def describe_reads(
    layouts: list[Layout],
    construct: Construct,
    config: dict,
    junction_rows: list[dict],
) -> list[dict]:
    """Structure rows for every read, ordered by site then read name."""
    site_ids: dict[str, list[int]] = {}
    breakpoint_ids: dict[str, list[int]] = {}
    for junction in junction_rows:
        site_ids.setdefault(junction["read"], []).append(junction["site_id"])
        breakpoint_ids.setdefault(junction["read"], []).append(junction["breakpoint_id"])
    rows = [
        describe_read(layout, construct, config, site_ids, breakpoint_ids)
        for layout in layouts
    ]
    rows.sort(key=lambda r: (r["site_id"] or "zz", r["read"]))
    return rows
