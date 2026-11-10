"""Reference genome access: contig lengths and the minimap2 index cache."""

from __future__ import annotations

import hashlib
import os
import struct
import subprocess
from pathlib import Path

from .construct import open_text
from .sam import parse_header_contigs
from .util import PipelineError, log, run_checked, warn


def is_index(path: str) -> bool:
    return path.endswith(".mmi")


def genome_contigs(genome: str) -> dict[str, int]:
    """Return contig lengths from a FASTA (via .fai when present) or a .mmi."""
    if is_index(genome):
        done = subprocess.run(
            ["minimap2", "-a", genome, "/dev/null"],
            capture_output=True,
            text=True,
        )
        contigs = parse_header_contigs(done.stdout.splitlines())
        if not contigs:
            raise PipelineError(f"Could not read contig names from {genome}")
        return contigs

    fai = Path(genome + ".fai")
    if fai.is_file():
        contigs = {}
        with open(fai, encoding="utf8") as handle:
            for line in handle:
                fields = line.split("\t")
                contigs[fields[0]] = int(fields[1])
        return contigs

    contigs = {}
    name = None
    length = 0
    with open_text(genome) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    contigs[name] = length
                name = line[1:].split()[0]
                length = 0
            else:
                length += len(line.strip())
    if name is not None:
        contigs[name] = length
    if not contigs:
        raise PipelineError(f"No sequences found in {genome}")
    return contigs


# What `minimap2 -x map-ont` builds: k-mer size, window, no homopolymer
# compression. An index built with other settings would silently change
# every alignment, since minimap2 takes these from the index, not the preset.
MAP_ONT_INDEX = {"k": 15, "w": 10, "hpc": False}


def _index_settings(path: Path) -> dict | None:
    """k, w and homopolymer compression from a .mmi header, or None if unreadable."""
    try:
        with open(path, "rb") as handle:
            header = handle.read(24)
    except OSError:
        return None
    if len(header) < 24 or header[:4] != b"MMI\x02":
        return None
    w, k, _bits, _sequences, flags = struct.unpack("<5I", header[4:24])
    return {"k": k, "w": w, "hpc": bool(flags & 1)}


def _index_beside(genome: str) -> str | None:
    """A map-ont index kept next to the genome FASTA, if one can be trusted.

    Looks for `genome.mmi` with the FASTA suffix replaced or appended. One built
    with other settings, or older than the FASTA, is passed over with a warning.
    """
    fasta = Path(genome)
    stem = fasta.name
    for suffix in (".gz", ".fa", ".fasta", ".fna"):
        if stem.endswith(suffix):
            stem = stem[: -len(suffix)]
    names = dict.fromkeys([f"{stem}.mmi", f"{fasta.name}.mmi"])
    for candidate in (fasta.parent / name for name in names):
        if not candidate.is_file():
            continue
        settings = _index_settings(candidate)
        if settings != MAP_ONT_INDEX:
            found = (
                "an unreadable header"
                if settings is None
                else ", ".join(f"{key}={value}" for key, value in settings.items())
            )
            warn(
                f"Not using {candidate}: built with {found}, not the map-ont "
                "settings (k=15, w=10, hpc=False)"
            )
            continue
        if candidate.stat().st_mtime < fasta.stat().st_mtime:
            warn(f"Not using {candidate}: it is older than {fasta}")
            continue
        return str(candidate)
    return None


def genome_index(config: dict) -> str:
    """Return a usable .mmi path: the genome itself, one kept beside it, or a cached build."""
    genome = config["genome"]
    if is_index(genome):
        return genome
    beside = _index_beside(genome)
    if beside:
        log(f"Using genome index {beside}")
        return beside
    cache = Path(config["mmi_cache"] or Path(config["output"]) / "index")
    cache.mkdir(parents=True, exist_ok=True)
    stat = os.stat(genome)
    key = hashlib.sha1(
        f"{Path(genome).resolve()}|{stat.st_size}|{stat.st_mtime_ns}".encode()
    ).hexdigest()[:12]
    index = cache / f"{Path(genome).name}.{key}.map-ont.mmi"
    if index.is_file():
        log(f"Using cached genome index {index}")
        return str(index)
    log(f"Building genome index {index}")
    temporary = index.with_suffix(".tmp")
    run_checked(
        [
            "minimap2",
            "-x",
            "map-ont",
            "-t",
            str(config["threads"]),
            "-d",
            str(temporary),
            genome,
        ]
    )
    temporary.replace(index)
    return str(index)


def classify_contigs(config: dict, contigs: dict[str, int]) -> dict[str, str]:
    """Label contigs primary/non_primary without relying on any naming pattern."""
    listed = config.get("primary_contigs")
    if listed:
        with open(listed, encoding="utf8") as handle:
            primary = {line.strip() for line in handle if line.strip()}
        unknown = primary - set(contigs)
        if unknown:
            raise PipelineError(
                "primary_contigs lists contigs absent from the genome: "
                + ", ".join(sorted(unknown)[:10])
            )
        return {c: "primary" if c in primary else "non_primary" for c in contigs}
    longest = max(contigs.values())
    threshold = longest * config["locate"]["non_primary_fraction"]
    return {c: "primary" if n >= threshold else "non_primary" for c, n in contigs.items()}
