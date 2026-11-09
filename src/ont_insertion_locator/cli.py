"""Command line entry point."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import __version__
from .config import load_config, parse_assignment
from .detect_anchor import run_detect_anchor
from .pipeline import STAGES, run_pipeline
from .util import PipelineError
from .validate import validate_inputs

EPILOG = """\
examples:
  insertion-locator run -c case.yaml
  insertion-locator run -c case.yaml --stage plot --stage report
  insertion-locator detect-anchor --genome genome.fa --construct c.fa -o draft.tsv
  insertion-locator run -c case.yaml --set locate.min_support=3
"""


def _common(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("-c", "--config", help="run configuration (YAML)")
    parser.add_argument("--sample", help="sample name")
    parser.add_argument("--reads", nargs="+", help="FASTQ file(s), raw or filtered")
    parser.add_argument("--genome", help="reference FASTA, or a .mmi index")
    parser.add_argument("--construct", help="construct FASTA (one sequence)")
    parser.add_argument("--segments", help="segment definition table (TSV)")
    parser.add_argument("--annotation", help="GFF3 or GTF for gene names (optional)")
    parser.add_argument("-o", "--output", help="output directory")
    parser.add_argument("-t", "--threads", type=int, help="threads for minimap2")
    parser.add_argument(
        "--set",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help="override any setting, e.g. locate.min_support=3",
    )


def _overrides(args: argparse.Namespace) -> list[dict]:
    direct = {
        key: getattr(args, key)
        for key in (
            "sample",
            "reads",
            "genome",
            "construct",
            "segments",
            "annotation",
            "output",
            "threads",
        )
        if getattr(args, key, None) is not None
    }
    return ([direct] if direct else []) + [parse_assignment(t) for t in args.set]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="insertion-locator",
        description=(
            "Locate an insertion's breakpoints on a reference genome and show "
            "the structure of the inserted sequence, from ONT reads."
        ),
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--version", action="version", version=__version__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    run = subparsers.add_parser("run", help="run the whole pipeline")
    _common(run)
    run.add_argument(
        "--stage",
        action="append",
        choices=STAGES,
        help="run only these stages (default: all)",
    )
    run.add_argument(
        "--force", action="store_true", help="recompute stages that already have output"
    )

    for name, help_text in (
        ("recall", "find reads carrying the anchor"),
        ("locate", "call breakpoints from recalled reads"),
        ("structure", "describe each read's insertion structure"),
        ("plot", "draw the figures"),
        ("report", "build the HTML report"),
    ):
        stage = subparsers.add_parser(name, help=help_text)
        _common(stage)
        stage.add_argument("--force", action="store_true")

    check = subparsers.add_parser("validate", help="check the inputs and stop")
    _common(check)

    anchor = subparsers.add_parser(
        "detect-anchor", help="draft a segment table from the genome comparison"
    )
    _common(anchor)
    return parser


def _stages_for(command: str, chosen: list[str] | None) -> tuple[str, ...]:
    if command == "run":
        if not chosen:
            return STAGES
        return tuple(s for s in STAGES if s in set(chosen))
    # A single stage name runs that stage and whatever it needs before it.
    return STAGES[: STAGES.index(command) + 1]


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.command == "detect-anchor":
            config = load_config(
                args.config, _overrides(args), required=("genome", "construct")
            )
            target = Path(args.output or "segments.draft.tsv")
            run_detect_anchor(config, target)
            return 0

        if args.command == "validate":
            config = load_config(args.config, _overrides(args))
            validate_inputs(config)
            print("Inputs are consistent.")
            return 0

        config = load_config(args.config, _overrides(args))
        stages = _stages_for(args.command, getattr(args, "stage", None))
        run_pipeline(config, stages, force=getattr(args, "force", False))
        return 0
    except PipelineError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("interrupted", file=sys.stderr)
        return 130


if __name__ == "__main__":
    raise SystemExit(main())
