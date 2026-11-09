"""Remember what produced the cached outputs, and refuse to mix them with others.

The recall pass can take hours, so its output is reused; that is only honest
while the inputs are the ones it was made from. Each cached stage keeps a small
record of them. Large files are identified by name and size, so moving a FASTQ
to another disk does not force a rescan; the construct and segment table are
small enough to compare by content, and a one-base edit there matters.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from .util import PipelineError, warn

RECORD = "inputs.json"


def _digest(path: str) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _name_and_size(path: str) -> list:
    return [Path(path).name, Path(path).stat().st_size]


def recall_inputs(config: dict) -> dict:
    inputs = {
        "reads": sorted(_name_and_size(r) for r in config["reads"]),
        "construct": _digest(config["construct"]),
        "segments": _digest(config["segments"]),
        "min_read_length": config["min_read_length"],
    }
    inputs.update({f"recall.{k}": v for k, v in config["recall"].items()})
    return inputs


def align_inputs(config: dict) -> dict:
    return {
        "genome": _name_and_size(config["genome"]),
        "construct": _digest(config["construct"]),
    }


def record_inputs(directory: Path, inputs: dict) -> None:
    (directory / RECORD).write_text(json.dumps(inputs, indent=2) + "\n", encoding="utf8")


def refuse_if_changed(directory: Path, inputs: dict) -> None:
    """Stop when the output in `directory` was made from different inputs."""
    path = directory / RECORD
    if not path.is_file():
        warn(
            f"{directory} has no record of the inputs that produced it, so it "
            "cannot be checked against this run. Reusing it; pass --force to "
            "recompute."
        )
        return
    recorded = json.loads(path.read_text(encoding="utf8"))
    changed = [key for key, value in inputs.items() if recorded.get(key) != value]
    if changed:
        raise PipelineError(
            f"The results in {directory} were made with a different "
            f"{', '.join(changed)}. Pass --force to recompute them, or choose "
            "another output directory."
        )
