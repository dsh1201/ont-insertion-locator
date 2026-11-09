"""End-to-end tests: synthetic cases with known answers, run through the CLI.

These are the tests that would catch a wrong breakpoint or a miscounted
tandem array, so they assert the numbers rather than only that it ran.
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from synthetic import config_for, human_like, plant_like  # noqa: E402

from ont_insertion_locator.cli import main  # noqa: E402
from ont_insertion_locator.util import read_tsv  # noqa: E402

needs_tools = pytest.mark.skipif(
    shutil.which("minimap2") is None or shutil.which("samtools") is None,
    reason="minimap2 and samtools are required",
)
TOLERANCE = 30


def run_case(case, tmp_path: Path) -> dict:
    output = tmp_path / "out"
    config_path = tmp_path / "case.yaml"
    config_path.write_text(yaml.safe_dump(config_for(case, output)))
    assert main(["run", "-c", str(config_path)]) == 0
    results = output / "03.results"
    return {
        "output": output,
        "breakpoints": read_tsv(results / "breakpoints.tsv"),
        "reads": read_tsv(results / "read_structure.tsv"),
        "junctions": read_tsv(results / "read_junctions.tsv"),
    }


def found_near(rows: list[dict], contig: str, position: int) -> list[dict]:
    return [
        row
        for row in rows
        if row["contig"] == contig and abs(int(row["pos"]) - position) <= TOLERANCE
    ]


@needs_tools
class TestHumanLike:
    @pytest.fixture(scope="class")
    def result(self, tmp_path_factory):
        root = tmp_path_factory.mktemp("humanlike")
        case = human_like(root / "case")
        return case, run_case(case, root)

    def test_every_planted_site_is_found(self, result):
        case, out = result
        for site in case.sites:
            assert found_near(
                out["breakpoints"], site["contig"], site["pos"]
            ), f"missed {site['contig']}:{site['pos']}"

    def test_no_extra_sites_on_other_contigs(self, result):
        case, out = result
        planted = {s["contig"] for s in case.sites}
        for row in out["breakpoints"]:
            if row["confidence"] != "high":
                continue
            assert row["contig"] in planted

    def test_both_ends_of_a_site_share_a_site_id(self, result):
        case, out = result
        for site in case.sites:
            rows = found_near(out["breakpoints"], site["contig"], site["pos"])
            assert len({r["site_id"] for r in rows}) == 1

    def test_background_reads_are_not_recalled(self, result):
        _, out = result
        assert not [r for r in out["reads"] if "background" in r["read"]]

    def test_single_copy_site_reports_one_copy(self, result):
        case, out = result
        single = next(s for s in case.sites if s["copies"] == 1)
        rows = found_near(out["breakpoints"], single["contig"], single["pos"])
        reads = {
            name
            for row in out["junctions"]
            if row["breakpoint_id"] in {r["breakpoint_id"] for r in rows}
            for name in [row["read"]]
        }
        spanning = [
            r
            for r in out["reads"]
            if r["read"] in reads and r["spans_insertion"] == "yes"
        ]
        assert spanning, "no read spanned the single-copy insertion"
        assert all(r["n_units_text"] == "1" for r in spanning)

    def test_tandem_site_reports_two_copies(self, result):
        case, out = result
        tandem = next(s for s in case.sites if s["copies"] == 2)
        rows = found_near(out["breakpoints"], tandem["contig"], tandem["pos"])
        ids = {r["breakpoint_id"] for r in rows}
        reads = {j["read"] for j in out["junctions"] if j["breakpoint_id"] in ids}
        spanning = [
            r
            for r in out["reads"]
            if r["read"] in reads and r["spans_insertion"] == "yes"
        ]
        assert spanning, "no read spanned the tandem insertion"
        assert all(r["n_units_text"] == "2" for r in spanning)

    def test_knock_in_at_the_arms_is_called_on_target(self, result):
        case, out = result
        arms = next(s for s in case.sites if s["on_target"])
        rows = found_near(out["breakpoints"], arms["contig"], arms["pos"])
        assert any(r["target_status"] == "on_target" for r in rows)

    def test_random_integration_is_called_off_target(self, result):
        case, out = result
        random_site = next(s for s in case.sites if not s["on_target"])
        rows = found_near(out["breakpoints"], random_site["contig"], random_site["pos"])
        assert all(r["target_status"] == "off_target" for r in rows)

    def test_backbone_only_site_is_flagged_and_not_counted_as_payload(self, result):
        """A site with the shared vector but none of this construct's payload."""
        case, out = result
        site = next(s for s in case.sites if s["backbone_only"])
        rows = found_near(out["breakpoints"], site["contig"], site["pos"])
        assert rows, "the backbone-only integration was not found at all"
        assert all("anchor_only" in r["flags"] for r in rows)
        assert all(int(r["n_reads_with_payload"]) == 0 for r in rows)

    def test_payload_site_is_not_flagged_anchor_only(self, result):
        case, out = result
        site = next(s for s in case.sites if s["on_target"])
        rows = found_near(out["breakpoints"], site["contig"], site["pos"])
        assert all("anchor_only" not in r["flags"] for r in rows)
        assert any(int(r["n_reads_with_payload"]) > 0 for r in rows)

    def test_genes_are_annotated_from_the_gff3(self, result):
        _, out = result
        assert any(r["gene"] or r["nearest_gene"] for r in out["breakpoints"])

    def test_report_and_figures_exist(self, result):
        _, out = result
        reports = list(out["output"].glob("*.insertion_report.html"))
        assert reports and reports[0].stat().st_size > 10000
        assert (out["output"] / "04.figures" / "sites_overview.png").is_file()


@needs_tools
class TestPlantLike:
    @pytest.fixture(scope="class")
    def result(self, tmp_path_factory):
        root = tmp_path_factory.mktemp("plantlike")
        case = plant_like(root / "case")
        return case, run_case(case, root)

    def test_chr_style_contigs_are_handled(self, result):
        case, out = result
        for site in case.sites:
            assert found_near(out["breakpoints"], site["contig"], site["pos"])

    def test_off_target_despite_arms_present_in_this_genome(self, result):
        """The arms exist here, but nothing landed at their locus."""
        case, out = result
        for row in out["breakpoints"]:
            assert row["target_status"] == "off_target"

    def test_organelle_contig_is_classified_non_primary(self, result):
        _, out = result
        output = out["output"]
        config = yaml.safe_load((output / "run_config.yaml").read_text())
        from ont_insertion_locator.genome import classify_contigs, genome_contigs

        contigs = genome_contigs(config["genome"])
        assert classify_contigs(config, contigs)["ChrC"] == "non_primary"

    def test_three_copy_array_is_counted(self, result):
        case, out = result
        array = next(s for s in case.sites if s["copies"] == 3)
        rows = found_near(out["breakpoints"], array["contig"], array["pos"])
        ids = {r["breakpoint_id"] for r in rows}
        reads = {j["read"] for j in out["junctions"] if j["breakpoint_id"] in ids}
        spanning = [
            r
            for r in out["reads"]
            if r["read"] in reads and r["spans_insertion"] == "yes"
        ]
        assert spanning
        assert all(r["n_units_text"] == "3" for r in spanning)
        assert all(r["arrangement"] == "head_to_tail" for r in spanning)

    def test_inverted_copy_is_reported_as_inverted(self, result):
        case, out = result
        site = next(s for s in case.sites if s["inverted"])
        rows = found_near(out["breakpoints"], site["contig"], site["pos"])
        ids = {r["breakpoint_id"] for r in rows}
        reads = {j["read"] for j in out["junctions"] if j["breakpoint_id"] in ids}
        arrangements = {
            r["arrangement"]
            for r in out["reads"]
            if r["read"] in reads and r["spans_insertion"] == "yes"
        }
        assert "inverted" in arrangements


@needs_tools
def test_run_without_annotation_still_works(tmp_path):
    case = human_like(tmp_path / "case")
    output = tmp_path / "out"
    config = config_for(case, output)
    del config["annotation"]
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump(config))
    assert main(["run", "-c", str(path)]) == 0
    rows = read_tsv(output / "03.results" / "breakpoints.tsv")
    assert rows
    assert all(row["gene"] == "" for row in rows)


@needs_tools
def test_stages_resume_without_recomputing(tmp_path):
    case = human_like(tmp_path / "case")
    output = tmp_path / "out"
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump(config_for(case, output)))
    assert main(["recall", "-c", str(path)]) == 0
    recalled = output / "01.recall" / "reads.fastq.gz"
    stamp = recalled.stat().st_mtime_ns
    assert main(["run", "-c", str(path)]) == 0
    assert recalled.stat().st_mtime_ns == stamp


def test_validate_rejects_mismatched_contig_names(tmp_path):
    case = human_like(tmp_path / "case")
    annotation = tmp_path / "renamed.gff3"
    annotation.write_text(
        "##gff-version 3\nchr1\ttest\tgene\t100\t200\t.\t+\t.\tID=g;Name=G\n"
    )
    config = config_for(case, tmp_path / "out")
    config["annotation"] = str(annotation)
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump(config))
    assert main(["validate", "-c", str(path)]) == 1


def test_contig_map_resolves_the_mismatch(tmp_path):
    case = human_like(tmp_path / "case")
    annotation = tmp_path / "renamed.gff3"
    annotation.write_text(
        "##gff-version 3\nchr1\ttest\tgene\t100\t200\t.\t+\t.\tID=g;Name=G\n"
    )
    mapping = tmp_path / "map.tsv"
    mapping.write_text("chr1\t1\n")
    config = config_for(case, tmp_path / "out")
    config["annotation"] = str(annotation)
    config["contig_map"] = str(mapping)
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump(config))
    assert main(["validate", "-c", str(path)]) == 0
