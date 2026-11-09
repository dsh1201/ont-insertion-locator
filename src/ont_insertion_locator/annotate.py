"""Optional gene annotation of breakpoints from any GFF3 or GTF file."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from .construct import open_text
from .util import PipelineError


def parse_attributes(text: str) -> dict[str, str]:
    """Parse a GFF3 (`k=v;`) or GTF (`k "v";`) attribute column."""
    out: dict[str, str] = {}
    for part in text.strip().rstrip(";").split(";"):
        part = part.strip()
        if not part:
            continue
        if '"' in part:
            key, _, value = part.partition(" ")
            out.setdefault(key.strip(), value.strip().strip('"'))
        elif "=" in part:
            key, _, value = part.partition("=")
            out.setdefault(key.strip(), value.strip())
        else:
            key, _, value = part.partition(" ")
            out.setdefault(key.strip(), value.strip())
    return out


def load_contig_map(path: str | None) -> dict[str, str]:
    """Read `annotation_contig<TAB>genome_contig` lines."""
    if not path:
        return {}
    mapping: dict[str, str] = {}
    with open(path, encoding="utf8") as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 2:
                raise PipelineError(f"{path}:{number}: expected two tab-separated columns")
            mapping[fields[0]] = fields[1]
    return mapping


@dataclass
class Annotation:
    genes: dict[str, list[tuple[int, int, str]]] = field(default_factory=dict)

    @property
    def contigs(self) -> set[str]:
        return set(self.genes)

    def lookup(self, contig: str, position: int) -> dict:
        """Return genes containing a 1-based position and the nearest one."""
        hits: list[str] = []
        nearest = ""
        distance: int | str = ""
        best = None
        for start, end, name in self.genes.get(contig, ()):
            if start <= position <= end:
                if name not in hits:
                    hits.append(name)
                continue
            gap = start - position if position < start else position - end
            if best is None or gap < best:
                best = gap
                nearest = name
        if hits:
            return {"gene": ",".join(hits), "nearest_gene": hits[0], "nearest_distance": 0}
        if best is not None:
            distance = best
        return {"gene": "", "nearest_gene": nearest, "nearest_distance": distance}


def load_annotation(config: dict) -> Annotation | None:
    path = config.get("annotation")
    if not path:
        return None
    if not Path(path).is_file():
        raise PipelineError(f"Annotation file not found: {path}")
    options = config["annotation_options"]
    wanted = options["feature_type"]
    priority = options["name_attributes"]
    mapping = load_contig_map(config.get("contig_map"))
    annotation = Annotation()
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != wanted:
                continue
            attributes = parse_attributes(fields[8])
            name = next((attributes[k] for k in priority if attributes.get(k)), "")
            if not name:
                continue
            contig = mapping.get(fields[0], fields[0])
            annotation.genes.setdefault(contig, []).append(
                (int(fields[3]), int(fields[4]), name)
            )
    if not annotation.genes:
        raise PipelineError(
            f"No '{wanted}' features with a usable name in {path}. "
            "Check annotation_options.feature_type and name_attributes."
        )
    return annotation


def check_contigs(annotation: Annotation, contigs: dict[str, int]) -> None:
    """Fail early when annotation and genome use different contig names."""
    absent = sorted(annotation.contigs - set(contigs))
    if absent:
        raise PipelineError(
            "Annotation contig names do not match the genome.\n"
            f"  In annotation only: {', '.join(absent[:15])}\n"
            f"  Genome contigs:     {', '.join(sorted(contigs)[:15])}\n"
            "Provide contig_map (annotation_contig<TAB>genome_contig) to translate."
        )
