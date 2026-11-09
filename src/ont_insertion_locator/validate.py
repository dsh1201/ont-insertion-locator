"""Check the inputs before any long-running work starts."""

from __future__ import annotations

from pathlib import Path

from .annotate import check_contigs, load_annotation
from .construct import load_construct
from .genome import classify_contigs, genome_contigs
from .util import PipelineError, log, require_tools, warn


def validate_inputs(config: dict) -> dict:
    """Load and cross-check every input; returns the pieces later stages need."""
    require_tools("minimap2", "samtools")

    for key in ("genome", "construct", "segments"):
        if not Path(config[key]).is_file():
            raise PipelineError(f"{key} file not found: {config[key]}")
    missing = [r for r in config["reads"] if not Path(r).is_file()]
    if missing:
        raise PipelineError("Read file(s) not found: " + ", ".join(missing))

    construct = load_construct(config["construct"], config["segments"])
    log(
        f"Construct {construct.name}: {construct.length:,} bp, "
        f"{len(construct.segments)} segment(s), "
        f"anchor(s): {', '.join(a.name for a in construct.anchors)}"
    )

    contigs = genome_contigs(config["genome"])
    classes = classify_contigs(config, contigs)
    primary = sum(1 for v in classes.values() if v == "primary")
    log(
        f"Genome: {len(contigs)} contig(s), {primary} classified primary, "
        f"{len(contigs) - primary} non-primary"
    )

    annotation = load_annotation(config)
    if annotation is not None:
        check_contigs(annotation, contigs)
        genes = sum(len(v) for v in annotation.genes.values())
        log(f"Annotation: {genes:,} feature(s) across {len(annotation.contigs)} contig(s)")
    else:
        log("No annotation given; breakpoints will carry coordinates only")

    core_lo, core_hi = construct.core
    if construct.homology and core_hi - core_lo < 100:
        warn("The construct core between the homology arms is under 100 bp")

    return {
        "construct": construct,
        "contigs": contigs,
        "contig_class": classes,
        "annotation": annotation,
    }
