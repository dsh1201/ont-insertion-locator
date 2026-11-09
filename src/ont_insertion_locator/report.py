"""A single self-contained HTML report: tables and figures in one file."""

from __future__ import annotations

import base64
import html
import json
from pathlib import Path

CSS = """
:root { color-scheme: light; --surface:#fcfcfb; --plane:#f9f9f7; --ink:#0b0b0b;
  --ink2:#52514e; --muted:#898781; --grid:#e1e0d9; --rule:#c3c2b7; --accent:#2a78d6; }
* { box-sizing:border-box; }
body { margin:0; padding:32px 16px 64px; background:var(--plane); color:var(--ink);
  font:15px/1.55 system-ui,-apple-system,"Segoe UI",sans-serif; }
main { max-width:1180px; margin:0 auto; }
h1 { font-size:24px; margin:0 0 4px; }
h2 { font-size:17px; margin:40px 0 10px; }
p.sub { color:var(--ink2); margin:0 0 28px; }
section { background:var(--surface); border:1px solid var(--grid); border-radius:10px;
  padding:20px 22px; margin-bottom:22px; }
table { border-collapse:collapse; width:100%; font-size:13px; }
th,td { text-align:left; padding:7px 10px; border-bottom:1px solid var(--grid);
  white-space:nowrap; font-variant-numeric:tabular-nums; }
th { color:var(--ink2); font-weight:600; }
tr:last-child td { border-bottom:none; }
td.wrap { white-space:normal; font-variant-numeric:normal; }
.scroll { overflow-x:auto; }
.tiles { display:flex; flex-wrap:wrap; gap:14px; margin:0 0 22px; }
.tile { background:var(--surface); border:1px solid var(--grid); border-radius:10px;
  padding:14px 18px; min-width:150px; }
.tile .v { font-size:26px; font-weight:600; }
.tile .k { color:var(--ink2); font-size:12.5px; }
.tag { display:inline-block; padding:1px 7px; border-radius:999px; font-size:11.5px;
  border:1px solid var(--rule); color:var(--ink2); }
.tag.low { border-color:#d03b3b; color:#a62a2a; }
img { width:100%; height:auto; display:block; border-radius:8px; }
figure { margin:0 0 10px; }
footer { color:var(--muted); font-size:12px; margin-top:28px; }
code { background:var(--plane); padding:1px 5px; border-radius:4px; font-size:12.5px; }
"""


def _cell(value) -> str:
    return html.escape("" if value is None else str(value))


def _table(columns: list[str], rows: list[dict], wrap: set[str] = frozenset()) -> str:
    head = "".join(f"<th>{_cell(c)}</th>" for c in columns)
    body = []
    for row in rows:
        cells = []
        for column in columns:
            value = row.get(column, "")
            if column == "confidence":
                css = "tag low" if value == "low" else "tag"
                cells.append(f'<td><span class="{css}">{_cell(value)}</span></td>')
            else:
                klass = ' class="wrap"' if column in wrap else ""
                cells.append(f"<td{klass}>{_cell(value)}</td>")
        body.append("<tr>" + "".join(cells) + "</tr>")
    return (
        '<div class="scroll"><table><thead><tr>'
        + head
        + "</tr></thead><tbody>"
        + "".join(body)
        + "</tbody></table></div>"
    )


def _image(path: Path) -> str:
    data = base64.b64encode(path.read_bytes()).decode("ascii")
    return f'<img alt="{_cell(path.stem)}" src="data:image/png;base64,{data}">'


def build_report(
    config: dict,
    summary: dict,
    breakpoints: list[dict],
    reads: list[dict],
    figures: dict[str, Path],
    versions: dict[str, str],
    path: Path,
) -> None:
    """Write the report, embedding every figure so the file travels alone."""
    sites = sorted({row["site_id"] for row in breakpoints})
    high = sorted({r["site_id"] for r in breakpoints if r["confidence"] == "high"})
    spanning = sum(1 for r in reads if r["spans_insertion"] == "yes")

    parts = [
        "<!doctype html><html lang='en'><head><meta charset='utf-8'>",
        "<meta name='viewport' content='width=device-width, initial-scale=1'>",
        f"<title>{_cell(config['sample'])} insertion report</title>",
        f"<style>{CSS}</style></head><body><main>",
        f"<h1>{_cell(config['sample'])} - insertion sites and structure</h1>",
        f"<p class='sub'>Construct <code>{_cell(Path(config['construct']).name)}</code>"
        f" against <code>{_cell(Path(config['genome']).name)}</code></p>",
        "<div class='tiles'>",
        f"<div class='tile'><div class='v'>{len(sites)}</div>"
        f"<div class='k'>site(s), {len(high)} high confidence</div></div>",
        f"<div class='tile'><div class='v'>{len(breakpoints)}</div>"
        "<div class='k'>breakpoint(s)</div></div>",
        f"<div class='tile'><div class='v'>{summary.get('reads_recalled', 0)}</div>"
        "<div class='k'>reads carrying the anchor</div></div>",
        f"<div class='tile'><div class='v'>{spanning}</div>"
        "<div class='k'>read(s) spanning an insertion</div></div>",
        "</div>",
    ]

    if "overview" in figures:
        parts += ["<section><h2>Sites by read support</h2>", _image(figures["overview"]), "</section>"]

    parts += [
        "<section><h2>Breakpoints</h2>",
        _table(
            [
                "site_id",
                "contig",
                "pos",
                "genome_side",
                "construct_end",
                "orientation",
                "junction_type",
                "n_reads",
                "n_reads_with_payload",
                "median_mapq",
                "contig_class",
                "target_status",
                "gene",
                "nearest_gene",
                "nearest_distance",
                "confidence",
                "flags",
            ],
            breakpoints,
            wrap={"flags", "gene"},
        ),
        "</section>",
    ]

    for site in sites:
        figure = figures.get(f"site_{site}")
        rows = [r for r in breakpoints if r["site_id"] == site]
        site_reads = [r for r in reads if str(site) in str(r["site_id"]).split(";")]
        parts.append(f"<section><h2>Site {site}</h2>")
        if figure is not None:
            parts.append("<figure>" + _image(figure) + "</figure>")
        parts.append(
            _table(
                [
                    "read",
                    "read_length",
                    "spans_insertion",
                    "n_units_text",
                    "arrangement",
                    "feature_string",
                    "flags",
                ],
                site_reads,
                wrap={"feature_string", "flags"},
            )
        )
        parts.append("</section>")

    parts += [
        "<section><h2>Run</h2>",
        _table(
            ["setting", "value"],
            [{"setting": k, "value": v} for k, v in _run_rows(config, summary)],
            wrap={"value"},
        ),
        "<h2>Tool versions</h2>",
        _table(
            ["tool", "version"],
            [{"tool": k, "version": v} for k, v in versions.items()],
            wrap={"version"},
        ),
        "</section>",
        "<footer>Positions are 1-based. A breakpoint is the last genomic base "
        "before construct sequence begins. Copy numbers written <code>&gt;=N</code> "
        "are lower bounds from reads that do not reach genome on both sides.</footer>",
        "</main></body></html>",
    ]
    path.write_text("".join(parts), encoding="utf8")


def _run_rows(config: dict, summary: dict) -> list[tuple[str, str]]:
    rows = [
        ("sample", config["sample"]),
        ("reads", ", ".join(Path(r).name for r in config["reads"])),
        ("genome", config["genome"]),
        ("annotation", config.get("annotation") or "(none)"),
        ("threads", config["threads"]),
    ]
    rows += [(f"recall.{k}", v) for k, v in config["recall"].items()]
    rows += [(f"locate.{k}", v) for k, v in config["locate"].items()]
    rows += [(k, v) for k, v in summary.items()]
    return [(k, json.dumps(v) if isinstance(v, (dict, list)) else str(v)) for k, v in rows]
