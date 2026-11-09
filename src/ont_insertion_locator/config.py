"""Run configuration: one YAML file, optionally overridden on the command line."""

from __future__ import annotations

import copy
from pathlib import Path
from typing import Any

import yaml

from .util import PipelineError, warn

DEFAULTS: dict[str, Any] = {
    "sample": None,
    "reads": None,
    "genome": None,
    "construct": None,
    "segments": None,
    "annotation": None,
    "output": None,
    "threads": 8,
    "mmi_cache": None,
    "contig_map": None,
    "primary_contigs": None,
    "min_read_length": 1000,
    "recall": {
        "min_identity": 0.90,
        "min_anchor_fraction": 0.90,
        "min_anchor_bp": None,
    },
    "locate": {
        "min_genome_block": 100,
        "min_construct_block": 50,
        "large_insertion": 50,
        "max_junction_gap": 200,
        "homology_edge_tolerance": 50,
        "homology_min_flank": 50,
        "high_mapq": 20,
        "cluster_window": 50,
        "min_support": 2,
        "site_distance": 1000,
        "target_window": 1000,
        "non_primary_fraction": 0.02,
    },
    "structure": {
        "complete_fraction": 0.90,
        "min_feature_bp": 50,
        "traversal_tolerance": 100,
    },
    "annotation_options": {
        "feature_type": "gene",
        "name_attributes": ["Name", "gene_name", "gene", "locus_tag", "ID"],
    },
    "plot": {
        "max_reads": 40,
        "flank": 3000,
    },
    "detect_anchor": {
        "min_identity": 80.0,
        "min_hit_length": 100,
        "min_anchor_length": 500,
    },
}

PATH_KEYS = (
    "genome",
    "construct",
    "segments",
    "annotation",
    "output",
    "mmi_cache",
    "contig_map",
    "primary_contigs",
)
RUN_REQUIRED = ("sample", "reads", "genome", "construct", "segments", "output")

# Settings older run files may still carry, so a case stays rerunnable from its
# own file. Each maps to why it no longer has any effect.
RETIRED = {
    "primary_only": "breakpoints on non-primary contigs are always reported and flagged",
    "locate.max_unexplained_gap": "every junction is now reported, flagged gapped_junction",
}


def _merge(base: dict, extra: dict, prefix: str = "") -> None:
    for key, value in extra.items():
        name = f"{prefix}{key}"
        if name in RETIRED:
            warn(f"Ignoring retired setting {name}: {RETIRED[name]}")
            continue
        if key not in base:
            raise PipelineError(f"Unknown configuration key: {name}")
        if isinstance(base[key], dict):
            if not isinstance(value, dict):
                raise PipelineError(f"Configuration key {name} must be a mapping")
            _merge(base[key], value, f"{name}.")
        else:
            base[key] = value


def _resolve(value: str, root: Path) -> str:
    path = Path(value).expanduser()
    return str(path if path.is_absolute() else (root / path).resolve())


def parse_assignment(text: str) -> dict:
    """Turn `locate.min_support=3` into a nested override mapping."""
    if "=" not in text:
        raise PipelineError(f"--set expects key=value, got: {text}")
    key, raw = text.split("=", 1)
    node: dict = {}
    out = node
    parts = key.split(".")
    for part in parts[:-1]:
        node[part] = {}
        node = node[part]
    node[parts[-1]] = yaml.safe_load(raw)
    return out


def load_config(
    path: str | None,
    overrides: list[dict],
    required: tuple[str, ...] = RUN_REQUIRED,
) -> dict:
    """Merge defaults, the YAML file and CLI overrides, then check required keys.

    Relative paths in the YAML file are resolved against the file's directory;
    relative paths given on the command line against the working directory.
    """
    config = copy.deepcopy(DEFAULTS)
    if path is not None:
        file_path = Path(path).expanduser().resolve()
        if not file_path.is_file():
            raise PipelineError(f"Configuration file not found: {file_path}")
        loaded = yaml.safe_load(file_path.read_text(encoding="utf8")) or {}
        if not isinstance(loaded, dict):
            raise PipelineError(f"{file_path} must contain a YAML mapping")
        _merge(config, loaded)
        for key in PATH_KEYS:
            if key in loaded and loaded[key]:
                config[key] = _resolve(loaded[key], file_path.parent)
        if "reads" in loaded and loaded["reads"]:
            config["reads"] = [
                _resolve(r, file_path.parent) for r in _as_list(loaded["reads"])
            ]

    cwd = Path.cwd()
    for override in overrides:
        _merge(config, override)
        for key in PATH_KEYS:
            if override.get(key):
                config[key] = _resolve(override[key], cwd)
        if override.get("reads"):
            config["reads"] = [_resolve(r, cwd) for r in _as_list(override["reads"])]

    if config["reads"]:
        config["reads"] = _as_list(config["reads"])
    missing = [key for key in required if not config.get(key)]
    if missing:
        raise PipelineError(
            "Missing required setting(s): "
            + ", ".join(missing)
            + ". Set them in the YAML file or on the command line."
        )
    return config


def _as_list(value: Any) -> list[str]:
    return [value] if isinstance(value, str) else list(value)
