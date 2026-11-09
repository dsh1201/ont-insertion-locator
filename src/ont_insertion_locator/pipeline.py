"""The stages, and the bookkeeping that lets a run resume where it stopped."""

from __future__ import annotations

import json
from pathlib import Path

import yaml

from . import __version__
from .align import CONSTRUCT_BAM, GENOME_BAM, align_recalled, load_bam
from .arms import locate_arms
from .construct import Construct
from .genome import genome_index
from .junctions import JUNCTION_COLUMNS, layouts_for_reads
from .plot import plot_overview, plot_site
from .provenance import align_inputs, recall_inputs, record_inputs, refuse_if_changed
from .recall import run_recall
from .report import build_report
from .sites import BREAKPOINT_COLUMNS, cluster, group_into_sites, label_junctions, summarise
from .structure import READ_COLUMNS, describe_reads, payload_reads, reads_past_payload
from .util import log, read_tsv, tool_version, write_tsv
from .validate import validate_inputs

STAGES = ("recall", "locate", "structure", "plot", "report")
DOWNSTREAM = STAGES[1:]


def _paths(config: dict) -> dict[str, Path]:
    out = Path(config["output"])
    return {
        "out": out,
        "recall": out / "01.recall",
        "align": out / "02.align",
        "results": out / "03.results",
        "figures": out / "04.figures",
        "report": out / f"{config['sample']}.insertion_report.html",
    }


def _done(path: Path, force: bool) -> bool:
    return path.exists() and not force


def stage_recall(config: dict, construct: Construct, paths: dict, force: bool) -> Path:
    reads = paths["recall"] / "reads.fastq.gz"
    if _done(reads, force):
        log("Recall: reusing existing recalled reads (pass --force to redo)")
    else:
        run_recall(config, construct, paths["recall"])
        record_inputs(paths["recall"], recall_inputs(config))
    return reads


def stage_locate(
    config: dict, context: dict, paths: dict, reads: Path, force: bool
) -> tuple[list[dict], list[dict], list]:
    construct: Construct = context["construct"]
    index = genome_index(config)
    genome_bam = paths["align"] / GENOME_BAM
    if _done(genome_bam, force) and _done(paths["align"] / CONSTRUCT_BAM, force):
        log("Locate: reusing existing alignments")
    else:
        align_recalled(config, index, reads, paths["align"])
        record_inputs(paths["align"], align_inputs(config))
    arm_loci = locate_arms(construct, index, config["threads"])

    contigs, genome_by_read = load_bam(paths["align"] / GENOME_BAM)
    _, construct_by_read = load_bam(paths["align"] / CONSTRUCT_BAM)
    layouts = layouts_for_reads(genome_by_read, construct_by_read, construct, config)
    with_payload = payload_reads(layouts)

    junctions = [j for layout in layouts for j in layout.junctions]
    clusters = cluster(junctions, config["locate"]["cluster_window"])
    site_ids = group_into_sites(clusters, config["locate"]["site_distance"])
    breakpoints = summarise(
        clusters,
        site_ids,
        config,
        construct,
        contigs or context["contigs"],
        context["contig_class"],
        context["annotation"],
        arm_loci,
        with_payload,
        reads_past_payload(layouts, construct),
    )
    junction_rows = label_junctions(clusters, breakpoints)

    paths["results"].mkdir(parents=True, exist_ok=True)
    write_tsv(paths["results"] / "breakpoints.tsv", BREAKPOINT_COLUMNS, breakpoints)
    write_tsv(
        paths["results"] / "read_junctions.tsv",
        ["site_id"] + JUNCTION_COLUMNS,
        junction_rows,
    )
    log(
        f"Locate: {len(breakpoints)} breakpoint(s) across "
        f"{len({r['site_id'] for r in breakpoints})} site(s)"
    )
    return breakpoints, junction_rows, layouts


def stage_structure(
    config: dict, context: dict, paths: dict, layouts: list, junction_rows: list[dict]
) -> list[dict]:
    rows = describe_reads(layouts, context["construct"], config, junction_rows)
    write_tsv(paths["results"] / "read_structure.tsv", READ_COLUMNS, rows)
    spanning = sum(1 for r in rows if r["spans_insertion"] == "yes")
    log(f"Structure: {len(rows)} read(s) described, {spanning} spanning an insertion")
    return rows


def stage_plot(
    config: dict,
    context: dict,
    paths: dict,
    breakpoints: list[dict],
    reads: list[dict],
    layouts: list,
) -> dict[str, Path]:
    figures: dict[str, Path] = {}
    if not breakpoints:
        log("Plot: no breakpoints to draw")
        return figures
    paths["figures"].mkdir(parents=True, exist_ok=True)
    by_name = {layout.read: layout for layout in layouts}

    overview = paths["figures"] / "sites_overview.png"
    plot_overview(breakpoints, overview)
    figures["overview"] = overview

    for site in sorted({row["site_id"] for row in breakpoints}):
        rows = [r for r in breakpoints if r["site_id"] == site]
        names = {
            r["read"]
            for r in reads
            if str(site) in str(r["site_id"]).split(";")
        }
        site_layouts = [by_name[n] for n in sorted(names) if n in by_name]
        if not site_layouts:
            continue
        path = paths["figures"] / f"site_{site}.png"
        plot_site(site, rows, site_layouts, reads, context["construct"], config, path)
        figures[f"site_{site}"] = path
    log(f"Plot: {len(figures)} figure(s) written to {paths['figures']}")
    return figures


def stage_report(
    config: dict,
    paths: dict,
    breakpoints: list[dict],
    reads: list[dict],
    figures: dict[str, Path],
) -> Path:
    summary_path = paths["recall"] / "summary.json"
    summary = json.loads(summary_path.read_text()) if summary_path.is_file() else {}
    versions = {
        "ont-insertion-locator": __version__,
        "minimap2": tool_version("minimap2"),
        "samtools": tool_version("samtools"),
    }
    build_report(config, summary, breakpoints, reads, figures, versions, paths["report"])
    log(f"Report: {paths['report']}")
    return paths["report"]


def run_pipeline(config: dict, stages: tuple[str, ...], force: bool) -> dict:
    """Run the requested stages in order, reusing earlier output where possible."""
    paths = _paths(config)
    paths["out"].mkdir(parents=True, exist_ok=True)
    context = validate_inputs(config)
    # Before run_config.yaml is rewritten: a refused run must leave the record
    # of what produced the existing results as it was.
    if not force and (paths["recall"] / "reads.fastq.gz").exists():
        refuse_if_changed(paths["recall"], recall_inputs(config))
    if (
        not force
        and any(stage in stages for stage in DOWNSTREAM)
        and (paths["align"] / GENOME_BAM).exists()
    ):
        refuse_if_changed(paths["align"], align_inputs(config))
    (paths["out"] / "run_config.yaml").write_text(
        yaml.safe_dump(config, sort_keys=False, allow_unicode=True), encoding="utf8"
    )

    reads = stage_recall(config, context["construct"], paths, force)

    # A later stage needs the read layouts, which live in memory rather than on
    # disk, so they are rebuilt from the cached alignments. That is cheap: the
    # costly pass over the full FASTQ has already been reused above.
    if not any(stage in stages for stage in DOWNSTREAM):
        return {"paths": paths}

    breakpoints, junction_rows, layouts = stage_locate(
        config, context, paths, reads, force
    )
    read_rows = stage_structure(config, context, paths, layouts, junction_rows)

    figures: dict[str, Path] = {}
    if "plot" in stages:
        figures = stage_plot(config, context, paths, breakpoints, read_rows, layouts)
    if "report" in stages:
        stage_report(config, paths, breakpoints, read_rows, figures)
    return {
        "paths": paths,
        "breakpoints": breakpoints,
        "reads": read_rows,
        "figures": figures,
    }
