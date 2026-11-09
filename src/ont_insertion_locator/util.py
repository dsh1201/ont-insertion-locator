"""Small shared helpers: errors, TSV I/O, logging and external commands."""

from __future__ import annotations

import csv
import shutil
import subprocess
import sys
from pathlib import Path


class PipelineError(RuntimeError):
    """A problem the user can act on; shown without a traceback."""


def log(message: str) -> None:
    print(f"[insertion-locator] {message}", file=sys.stderr, flush=True)


def warn(message: str) -> None:
    print(f"[insertion-locator] WARNING: {message}", file=sys.stderr, flush=True)


def write_tsv(path: Path, columns: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf8") as handle:
        writer = csv.DictWriter(
            handle, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def require_tools(*tools: str) -> None:
    missing = [t for t in tools if shutil.which(t) is None]
    if missing:
        raise PipelineError(
            f"Required tool(s) not found on PATH: {', '.join(missing)}. "
            "See the installation section of the README."
        )


def run_checked(cmd: list[str], stderr_path: Path | None = None) -> None:
    """Run a command, raising PipelineError with its stderr on failure."""
    if stderr_path is not None:
        stderr_path.parent.mkdir(parents=True, exist_ok=True)
        with open(stderr_path, "w", encoding="utf8") as err:
            code = subprocess.run(cmd, stderr=err, stdout=subprocess.DEVNULL).returncode
        if code != 0:
            raise PipelineError(
                f"Command failed ({code}): {' '.join(cmd)}\nSee {stderr_path}"
            )
        return
    done = subprocess.run(cmd, capture_output=True, text=True)
    if done.returncode != 0:
        raise PipelineError(
            f"Command failed ({done.returncode}): {' '.join(cmd)}\n{done.stderr}"
        )


def tool_version(tool: str) -> str:
    try:
        done = subprocess.run(
            [tool, "--version"], capture_output=True, text=True, timeout=30
        )
    except (OSError, subprocess.TimeoutExpired):
        return "unavailable"
    lines = (done.stdout or done.stderr).strip().splitlines()
    return lines[0] if lines else "unknown"
