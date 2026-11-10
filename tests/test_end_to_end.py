"""End-to-end tests: synthetic cases with known answers, run through the CLI.

These are the tests that would catch a wrong breakpoint or a miscounted
tandem array, so they assert the numbers rather than only that it ran.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from synthetic import build_case, config_for, human_like, plant_like  # noqa: E402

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
def test_insertion_on_a_small_contig_is_reported_and_flagged(tmp_path):
    """At the shipped thresholds: an organelle-sized contig, 1.5% of the longest."""
    case = build_case(
        tmp_path / "case",
        name="organelle",
        contigs={"Chr1": 400000, "ChrC": 6000},
        arm_locus=("Chr1", 200000),
        insertions=[
            {"contig": "Chr1", "pos": 100000, "reads": 4},
            {"contig": "ChrC", "pos": 3000, "reads": 4},
        ],
        seed=31,
    )
    out = run_case(case, tmp_path)

    on_organelle = found_near(out["breakpoints"], "ChrC", 3000)
    assert on_organelle, "the insertion on the small contig was not reported"
    assert all("non_primary_contig" in r["flags"] for r in on_organelle)
    assert all(r["confidence"] == "low" for r in on_organelle)

    on_chromosome = found_near(out["breakpoints"], "Chr1", 100000)
    assert on_chromosome
    assert all("non_primary_contig" not in r["flags"] for r in on_chromosome)


@needs_tools
def test_junction_behind_a_long_unclaimed_stretch_is_flagged_not_dropped(tmp_path):
    case = build_case(
        tmp_path / "case",
        name="widegap",
        contigs={"1": 60000},
        arm_locus=("1", 40000),
        insertions=[{"contig": "1", "pos": 20000, "reads": 4, "unclaimed_left": 2500}],
        seed=37,
    )
    out = run_case(case, tmp_path)
    gapped = [
        r
        for r in found_near(out["breakpoints"], "1", 20000)
        if "gapped_junction" in r["flags"]
    ]
    assert gapped, "the junction behind the unclaimed stretch was dropped"
    assert all(r["confidence"] == "low" for r in gapped)
    assert all(int(r["median_read_gap"]) > 2000 for r in gapped)


@needs_tools
def test_reads_ending_before_the_payload_are_not_called_another_construct(tmp_path):
    case = build_case(
        tmp_path / "case",
        name="shortreads",
        contigs={"1": 60000},
        arm_locus=("1", 40000),
        insertions=[
            {"contig": "1", "pos": 20000, "reads": 4, "stops_before_payload": True}
        ],
        seed=43,
    )
    out = run_case(case, tmp_path)
    rows = found_near(out["breakpoints"], "1", 20000)
    assert rows, "the site was not reported at all"
    assert all("payload_not_reached" in r["flags"] for r in rows)
    assert all("anchor_only" not in r["flags"] for r in rows)
    assert all(int(r["n_reads_with_payload"]) == 0 for r in rows)


@needs_tools
def test_arms_absent_from_the_genome_leave_target_status_blank(tmp_path, capsys):
    case = build_case(
        tmp_path / "case",
        name="foreignarms",
        contigs={"1": 60000},
        arm_locus=("1", 40000),
        insertions=[{"contig": "1", "pos": 20000, "reads": 4}],
        seed=41,
        foreign_arms=True,
    )
    out = run_case(case, tmp_path)
    assert found_near(out["breakpoints"], "1", 20000)
    assert all(r["target_status"] == "" for r in out["breakpoints"])
    warnings = [
        line for line in capsys.readouterr().err.splitlines() if "WARNING" in line
    ]
    assert any("homology arms" in w and "blank" in w for w in warnings)


@needs_tools
def test_older_run_file_with_retired_settings_still_loads(tmp_path, capsys):
    case = human_like(tmp_path / "case")
    config = config_for(case, tmp_path / "out")
    config["primary_only"] = True
    config["locate"] = {"max_unexplained_gap": 2000}
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump(config))
    assert main(["validate", "-c", str(path)]) == 0
    error = capsys.readouterr().err
    assert "primary_only" in error
    assert "locate.max_unexplained_gap" in error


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


def _index_beside(genome: Path, name: str, *preset: str) -> Path:
    """Build a minimap2 index next to the genome, as a user would keep one."""
    index = genome.parent / name
    subprocess.run(
        ["minimap2", *preset, "-d", str(index), str(genome)],
        check=True,
        capture_output=True,
    )
    return index


def _case_with_run_file(tmp_path: Path):
    case = human_like(tmp_path / "case")
    output = tmp_path / "out"
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump(config_for(case, output)))
    return case, output, path


@needs_tools
@pytest.mark.parametrize("name", ["genome.mmi", "genome.fa.mmi"])
def test_index_kept_beside_the_genome_is_used_instead_of_rebuilt(
    tmp_path, capsys, name
):
    case, output, path = _case_with_run_file(tmp_path)
    index = _index_beside(case.genome, name, "-x", "map-ont")

    assert main(["run", "-c", str(path)]) == 0
    assert not (output / "index").exists()
    assert str(index) in capsys.readouterr().err
    assert found_near(read_tsv(output / "03.results" / "breakpoints.tsv"), "2", 15000)


@needs_tools
def test_index_built_for_another_preset_is_not_used(tmp_path, capsys):
    case, output, path = _case_with_run_file(tmp_path)
    _index_beside(case.genome, "genome.mmi", "-x", "sr")

    assert main(["run", "-c", str(path)]) == 0
    assert list((output / "index").glob("*.mmi"))
    error = capsys.readouterr().err
    assert "genome.mmi" in error and "k=21" in error


@needs_tools
def test_index_older_than_the_genome_is_not_used(tmp_path, capsys):
    case, output, path = _case_with_run_file(tmp_path)
    index = _index_beside(case.genome, "genome.mmi", "-x", "map-ont")
    stamp = case.genome.stat().st_mtime
    os.utime(index, (stamp - 3600, stamp - 3600))

    assert main(["run", "-c", str(path)]) == 0
    assert list((output / "index").glob("*.mmi"))
    assert "older than" in capsys.readouterr().err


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


def _edited_run(path: Path, **changes) -> None:
    """Rewrite a run file with some settings changed, as a user would."""
    config = yaml.safe_load(path.read_text())
    config.update(changes)
    path.write_text(yaml.safe_dump(config))


@needs_tools
def test_changed_recall_setting_refuses_to_reuse_recalled_reads(tmp_path, capsys):
    case = human_like(tmp_path / "case")
    output = tmp_path / "out"
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump(config_for(case, output)))
    assert main(["run", "-c", str(path)]) == 0
    capsys.readouterr()
    recorded = (output / "run_config.yaml").read_text()

    _edited_run(path, recall={"min_identity": 0.5})
    assert main(["run", "-c", str(path)]) == 1
    error = capsys.readouterr().err
    assert "recall.min_identity" in error
    assert "--force" in error
    assert (output / "run_config.yaml").read_text() == recorded


@needs_tools
def test_different_genome_refuses_to_reuse_alignments(tmp_path, capsys):
    case = human_like(tmp_path / "case")
    output = tmp_path / "out"
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump(config_for(case, output)))
    assert main(["run", "-c", str(path)]) == 0
    capsys.readouterr()

    other = tmp_path / "other_genome.fa"
    other.write_text(case.genome.read_text() + ">extra\nACGTACGT\n")
    _edited_run(path, genome=str(other))
    assert main(["run", "-c", str(path)]) == 1
    assert "genome" in capsys.readouterr().err.split("different", 1)[1]


@needs_tools
def test_edited_segment_table_refuses_to_reuse_recalled_reads(tmp_path, capsys):
    case = human_like(tmp_path / "case")
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump(config_for(case, tmp_path / "out")))
    assert main(["run", "-c", str(path)]) == 0
    capsys.readouterr()

    case.segments.write_text(case.segments.read_text().replace("3HA", "right_arm"))
    assert main(["run", "-c", str(path)]) == 1
    assert "segments" in capsys.readouterr().err.split("different", 1)[1]


@needs_tools
def test_force_recomputes_after_a_changed_setting(tmp_path):
    case = human_like(tmp_path / "case")
    output = tmp_path / "out"
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump(config_for(case, output)))
    assert main(["run", "-c", str(path)]) == 0

    _edited_run(path, recall={"min_identity": 0.5})
    assert main(["run", "-c", str(path), "--force"]) == 0
    assert yaml.safe_load((output / "run_config.yaml").read_text())["recall"][
        "min_identity"
    ] == 0.5
    assert main(["run", "-c", str(path)]) == 0


@needs_tools
def test_changed_breakpoint_threshold_applies_without_force(tmp_path):
    """Breakpoints are rebuilt from the alignments, so this needs no recompute."""
    case = human_like(tmp_path / "case")
    output = tmp_path / "out"
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump(config_for(case, output)))
    assert main(["run", "-c", str(path)]) == 0

    assert main(["run", "-c", str(path), "--set", "locate.min_support=100"]) == 0
    rows = read_tsv(output / "03.results" / "breakpoints.tsv")
    assert rows and all("low_support" in r["flags"] for r in rows)


@needs_tools
def test_moving_the_reads_does_not_force_a_rescan(tmp_path):
    case = human_like(tmp_path / "case")
    output = tmp_path / "out"
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump(config_for(case, output)))
    assert main(["run", "-c", str(path)]) == 0
    recalled = output / "01.recall" / "reads.fastq.gz"
    stamp = recalled.stat().st_mtime_ns

    elsewhere = tmp_path / "other_disk"
    elsewhere.mkdir()
    moved = elsewhere / case.reads.name
    case.reads.rename(moved)
    _edited_run(path, reads=[str(moved)])
    assert main(["run", "-c", str(path)]) == 0
    assert recalled.stat().st_mtime_ns == stamp


@needs_tools
def test_output_without_a_record_of_its_inputs_is_used_with_a_warning(tmp_path, capsys):
    """Results from before inputs were recorded: unverifiable, not known stale."""
    case = human_like(tmp_path / "case")
    output = tmp_path / "out"
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump(config_for(case, output)))
    assert main(["run", "-c", str(path)]) == 0
    (output / "01.recall" / "inputs.json").unlink()
    capsys.readouterr()

    assert main(["run", "-c", str(path)]) == 0
    warnings = [
        line for line in capsys.readouterr().err.splitlines() if "WARNING" in line
    ]
    assert any("01.recall" in w and "--force" in w for w in warnings)


def test_detect_anchor_without_blastn_reports_the_missing_tool(
    tmp_path, monkeypatch, capsys
):
    case = human_like(tmp_path / "case")
    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    code = main(
        [
            "detect-anchor",
            "--genome",
            str(case.genome),
            "--construct",
            str(case.construct),
            "-o",
            str(tmp_path / "draft.tsv"),
        ]
    )
    assert code == 1
    assert "blastn" in capsys.readouterr().err


@needs_tools
def test_validate_rejects_mismatched_contig_names(tmp_path, capsys):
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
    error = capsys.readouterr().err
    assert "do not match the genome" in error
    assert "contig_map" in error


@needs_tools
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
