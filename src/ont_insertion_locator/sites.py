"""Group per-read junctions into insertion sites and judge their confidence.

Nothing is discarded here. A junction seen in only one read, or on a contig
that is not a main chromosome, or whose read could sit in several places, is
reported with that stated on the row.
"""

from __future__ import annotations

import statistics
from collections import Counter, defaultdict

from .annotate import Annotation
from .construct import Construct

BREAKPOINT_COLUMNS = [
    "site_id",
    "breakpoint_id",
    "sample",
    "contig",
    "pos",
    "pos_min",
    "pos_max",
    "genome_side",
    "construct_end",
    "construct_pos",
    "orientation",
    "junction_type",
    "n_reads",
    "n_reads_with_payload",
    "n_high_mapq",
    "median_mapq",
    "max_candidate_positions",
    "median_read_gap",
    "contig_length",
    "contig_class",
    "target_status",
    "gene",
    "nearest_gene",
    "nearest_distance",
    "confidence",
    "flags",
]


def cluster(junctions: list[dict], window: int) -> list[list[dict]]:
    """Group junctions by contig and side, merging those within `window`."""
    grouped: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for junction in junctions:
        grouped[(junction["contig"], junction["genome_side"])].append(junction)
    clusters: list[list[dict]] = []
    for key in sorted(grouped):
        ordered = sorted(grouped[key], key=lambda j: j["pos"])
        current = [ordered[0]]
        for junction in ordered[1:]:
            if junction["pos"] - current[-1]["pos"] <= window:
                current.append(junction)
            else:
                clusters.append(current)
                current = [junction]
        clusters.append(current)
    return clusters


def group_into_sites(clusters: list[list[dict]], distance: int) -> list[int]:
    """Give clusters a site id, joining those sharing a read or lying close by.

    The two ends of one insertion are separate breakpoints but one site, and
    the reads that cross the insertion tie them together.
    """
    parent = list(range(len(clusters)))

    def root(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    spans = [
        (
            c[0]["contig"],
            min(j["pos"] for j in c),
            max(j["pos"] for j in c),
            {j["read"] for j in c},
        )
        for c in clusters
    ]
    for i, a in enumerate(spans):
        for k in range(i + 1, len(spans)):
            b = spans[k]
            if a[0] != b[0]:
                continue
            apart = max(a[1], b[1]) - min(a[2], b[2])
            if apart <= distance or a[3] & b[3]:
                parent[root(i)] = root(k)
    return [root(i) for i in range(len(clusters))]


def _majority(values: list) -> str:
    return str(Counter(values).most_common(1)[0][0])


def _target_status(
    contig: str,
    position: int,
    construct: Construct,
    arm_loci: list,
    window: int,
) -> str:
    """On-target when the breakpoint lies where the homology arms came from.

    Blank when the construct declares no arms, or when the arms could not be
    placed on this genome, since there is then no intended site to compare
    against. Junction shape is not used: an arm-shaped junction at a locus the
    arms do not come from is an off-target event that merely looks tidy.
    """
    if not construct.homology or not arm_loci:
        return ""
    longest = max(arm.length for arm in construct.homology)
    for locus in arm_loci:
        if locus.contig == contig and locus.distance_to(position) <= longest + window:
            return "on_target"
    return "off_target"


def summarise(
    clusters: list[list[dict]],
    site_ids: list[int],
    config: dict,
    construct: Construct,
    contigs: dict[str, int],
    contig_class: dict[str, str],
    annotation: Annotation | None,
    arm_loci: list | None = None,
    with_payload: set[str] | None = None,
    past_payload: set[str] | None = None,
) -> list[dict]:
    """One row per breakpoint cluster, with support, flags and annotation."""
    options = config["locate"]
    renumber = {old: new for new, old in enumerate(sorted(set(site_ids)), 1)}
    rows: list[dict] = []

    for index, (cluster_rows, site) in enumerate(zip(clusters, site_ids), 1):
        positions = [row["pos"] for row in cluster_rows]
        mapqs = [row["mapq"] for row in cluster_rows]
        reads = {row["read"] for row in cluster_rows}
        high = {row["read"] for row in cluster_rows if row["mapq"] >= options["high_mapq"]}
        candidates = max(row["candidate_positions"] for row in cluster_rows)
        contig = cluster_rows[0]["contig"]
        position = int(statistics.median(positions))

        flags = []
        if len(reads) < options["min_support"]:
            flags.append("low_support")
        if not high:
            flags.append("low_mapq")
        if candidates > 1:
            flags.append("multi_mapping")
        classification = contig_class.get(contig, "primary")
        if classification != "primary":
            flags.append("non_primary_contig")
        if any(row["junction_type"] == "gapped" for row in cluster_rows):
            flags.append("gapped_junction")
        payload_here = len(reads & (with_payload or set()))
        has_payload_segment = any(s.role == "payload" for s in construct.segments)
        if has_payload_segment and with_payload is not None and payload_here == 0:
            # Only a read that carries on past where the payload belongs is
            # evidence it is missing; reads that end first leave it unknown.
            flags.append(
                "anchor_only" if reads & (past_payload or set()) else "payload_not_reached"
            )

        row = {
            "site_id": renumber[site],
            "breakpoint_id": index,
            "sample": config["sample"],
            "contig": contig,
            "pos": position,
            "pos_min": min(positions),
            "pos_max": max(positions),
            "genome_side": cluster_rows[0]["genome_side"],
            "construct_end": _majority([r["construct_end"] for r in cluster_rows]),
            "construct_pos": int(
                statistics.median([r["construct_pos"] for r in cluster_rows])
            ),
            "orientation": _majority([r["orientation"] for r in cluster_rows]),
            "junction_type": _majority([r["junction_type"] for r in cluster_rows]),
            "n_reads": len(reads),
            "n_reads_with_payload": payload_here if with_payload is not None else "",
            "n_high_mapq": len(high),
            "median_mapq": int(statistics.median(mapqs)),
            "max_candidate_positions": candidates,
            "median_read_gap": int(statistics.median([r["read_gap"] for r in cluster_rows])),
            "contig_length": contigs.get(contig, ""),
            "contig_class": classification,
            "target_status": _target_status(
                contig,
                position,
                construct,
                arm_loci or [],
                options["target_window"],
            ),
            "confidence": "high" if not flags else "low",
            "flags": ";".join(flags),
        }
        row.update(
            annotation.lookup(contig, position)
            if annotation is not None
            else {"gene": "", "nearest_gene": "", "nearest_distance": ""}
        )
        rows.append(row)

    rows.sort(key=lambda r: (r["site_id"], r["contig"], r["pos"]))
    return rows


def label_junctions(
    clusters: list[list[dict]], rows: list[dict]
) -> list[dict]:
    """Stamp each per-read junction with the breakpoint id it belongs to."""
    by_index = {row["breakpoint_id"]: row for row in rows}
    out: list[dict] = []
    for index, cluster_rows in enumerate(clusters, 1):
        for junction in cluster_rows:
            labelled = dict(junction)
            labelled["breakpoint_id"] = index
            labelled["site_id"] = by_index[index]["site_id"]
            out.append(labelled)
    return out
