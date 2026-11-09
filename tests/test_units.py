"""Unit tests for coordinate handling, config, construct and clustering."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from ont_insertion_locator.annotate import Annotation, parse_attributes  # noqa: E402
from ont_insertion_locator.config import load_config, parse_assignment  # noqa: E402
from ont_insertion_locator.construct import load_construct  # noqa: E402
from ont_insertion_locator.genome import classify_contigs  # noqa: E402
from ont_insertion_locator.sam import parse_sam_line  # noqa: E402
from ont_insertion_locator.sites import cluster, group_into_sites  # noqa: E402
from ont_insertion_locator.util import PipelineError  # noqa: E402


def sam(flag: int, cigar: str, pos: int = 101, nm: int = 0) -> str:
    return "\t".join(
        ["r1", str(flag), "chr1", str(pos), "60", cigar, "*", "0", "0", "A" * 10, "*", f"NM:i:{nm}"]
    )


class TestSamCoordinates:
    def test_forward_clipping(self):
        aln = parse_sam_line(sam(0, "10S100M20S"))
        assert (aln.qstart, aln.qend, aln.qlen) == (10, 110, 130)
        assert (aln.rstart, aln.rend, aln.strand) == (100, 200, "+")

    def test_reverse_coordinates_are_on_the_original_read(self):
        aln = parse_sam_line(sam(16, "10S100M20S"))
        # In the original read the 20S clip comes first.
        assert (aln.qstart, aln.qend) == (20, 120)
        assert aln.strand == "-"

    def test_query_to_ref_follows_indels(self):
        aln = parse_sam_line(sam(0, "50M10D50M"))
        assert aln.query_to_ref(0) == 100
        assert aln.query_to_ref(50) == 150
        assert aln.query_to_ref(51) == 161

    def test_round_trip_through_ref_to_query(self):
        aln = parse_sam_line(sam(0, "40M5I40M"))
        for q in (0, 20, 40, 45, 60, 85):
            r = aln.query_to_ref(q)
            assert abs(aln.ref_to_query(r) - q) <= 5

    def test_reverse_round_trip(self):
        aln = parse_sam_line(sam(16, "5S60M5S"))
        for q in range(aln.qstart, aln.qend, 10):
            r = aln.query_to_ref(q)
            assert abs(aln.ref_to_query(r) - q) <= 1

    def test_identity_from_nm(self):
        aln = parse_sam_line(sam(0, "100M", nm=10))
        assert aln.identity == pytest.approx(0.90)

    def test_unmapped_and_header_are_skipped(self):
        assert parse_sam_line("@HD\tVN:1.6") is None
        assert parse_sam_line(sam(4, "*")) is None

    def test_clipped_keeps_reference_span_consistent(self):
        aln = parse_sam_line(sam(0, "200M"))
        part = aln.clipped(50, 150)
        assert (part.qstart, part.qend) == (50, 150)
        assert part.rend - part.rstart == 100

    def test_split_at_insertions(self):
        aln = parse_sam_line(sam(0, "100M500I100M"))
        pieces = aln.split_at_insertions(50)
        assert len(pieces) == 2
        assert pieces[0].qlength == 100 and pieces[1].qlength == 100
        assert pieces[1].qstart - pieces[0].qend == 500

    def test_split_ignores_short_insertions(self):
        aln = parse_sam_line(sam(0, "100M10I100M"))
        assert len(aln.split_at_insertions(50)) == 1


class TestConstruct:
    def write(self, tmp_path, rows, length=4000):
        fasta = tmp_path / "c.fa"
        fasta.write_text(">c\n" + "A" * length + "\n")
        table = tmp_path / "s.tsv"
        table.write_text("name\tstart\tend\trole\tanchor\n" + "".join(rows))
        return fasta, table

    def test_loads_valid_table(self, tmp_path):
        fasta, table = self.write(
            tmp_path,
            [
                "5HA\t1\t500\thomology_5\tno\n",
                "anchor\t501\t2000\tother\tyes\n",
                "payload\t2001\t3500\tpayload\tno\n",
                "3HA\t3501\t4000\thomology_3\tno\n",
            ],
        )
        construct = load_construct(fasta, table)
        assert construct.length == 4000
        assert [s.name for s in construct.anchors] == ["anchor"]
        assert construct.core == (500, 3500)

    def test_requires_an_anchor(self, tmp_path):
        fasta, table = self.write(tmp_path, ["a\t1\t4000\tother\tno\n"])
        with pytest.raises(PipelineError, match="anchor"):
            load_construct(fasta, table)

    def test_rejects_overlapping_segments(self, tmp_path):
        fasta, table = self.write(
            tmp_path, ["a\t1\t2000\tother\tyes\n", "b\t1500\t3000\tother\tno\n"]
        )
        with pytest.raises(PipelineError, match="overlap"):
            load_construct(fasta, table)

    def test_rejects_coordinates_beyond_the_sequence(self, tmp_path):
        fasta, table = self.write(tmp_path, ["a\t1\t9000\tother\tyes\n"])
        with pytest.raises(PipelineError, match="outside"):
            load_construct(fasta, table)

    def test_rejects_anchor_on_a_homology_arm(self, tmp_path):
        fasta, table = self.write(
            tmp_path, ["a\t1\t600\thomology_5\tyes\n", "b\t700\t4000\tother\tno\n"]
        )
        with pytest.raises(PipelineError, match="homology arm and an anchor"):
            load_construct(fasta, table)


class TestConfig:
    def test_yaml_paths_resolve_against_the_file(self, tmp_path):
        (tmp_path / "g.fa").write_text(">1\nAC\n")
        path = tmp_path / "case.yaml"
        path.write_text(
            yaml.safe_dump(
                {
                    "sample": "s",
                    "reads": ["r.fastq.gz"],
                    "genome": "g.fa",
                    "construct": "c.fa",
                    "segments": "s.tsv",
                    "output": "out",
                }
            )
        )
        config = load_config(str(path), [])
        assert config["genome"] == str(tmp_path / "g.fa")
        assert config["reads"] == [str(tmp_path / "r.fastq.gz")]

    def test_unknown_key_is_rejected(self, tmp_path):
        path = tmp_path / "case.yaml"
        path.write_text(yaml.safe_dump({"nonsense": 1}))
        with pytest.raises(PipelineError, match="Unknown configuration key"):
            load_config(str(path), [])

    def test_missing_required_keys_are_named(self):
        with pytest.raises(PipelineError, match="sample"):
            load_config(None, [])

    def test_dotted_override(self):
        assert parse_assignment("locate.min_support=3") == {
            "locate": {"min_support": 3}
        }

    def test_override_wins_over_file(self, tmp_path):
        path = tmp_path / "case.yaml"
        path.write_text(
            yaml.safe_dump(
                {
                    "sample": "s",
                    "reads": ["r.fq"],
                    "genome": "g.fa",
                    "construct": "c.fa",
                    "segments": "s.tsv",
                    "output": "o",
                    "locate": {"min_support": 2},
                }
            )
        )
        config = load_config(str(path), [parse_assignment("locate.min_support=5")])
        assert config["locate"]["min_support"] == 5


class TestAnnotation:
    def test_gff3_attributes(self):
        attributes = parse_attributes("ID=gene:X;Name=ABC;biotype=protein_coding")
        assert attributes["Name"] == "ABC"

    def test_gtf_attributes(self):
        attributes = parse_attributes('gene_id "ENSG1"; gene_name "ABC";')
        assert attributes["gene_name"] == "ABC"

    def test_lookup_inside_and_nearest(self):
        annotation = Annotation({"1": [(100, 200, "A"), (500, 600, "B")]})
        assert annotation.lookup("1", 150)["gene"] == "A"
        outside = annotation.lookup("1", 300)
        assert outside["gene"] == ""
        assert outside["nearest_gene"] == "A"
        assert outside["nearest_distance"] == 100

    def test_lookup_on_unknown_contig_is_blank(self):
        annotation = Annotation({"1": [(1, 2, "A")]})
        assert annotation.lookup("nope", 5)["nearest_gene"] == ""


class TestContigClass:
    def test_length_based_classification(self):
        config = {"locate": {"non_primary_fraction": 0.02}, "primary_contigs": None}
        classes = classify_contigs(config, {"big": 100000, "small": 500})
        assert classes == {"big": "primary", "small": "non_primary"}

    def test_explicit_list_overrides_length(self, tmp_path):
        listing = tmp_path / "primary.txt"
        listing.write_text("small\n")
        config = {
            "locate": {"non_primary_fraction": 0.02},
            "primary_contigs": str(listing),
        }
        classes = classify_contigs(config, {"big": 100000, "small": 500})
        assert classes == {"big": "non_primary", "small": "primary"}


def junction(read, contig, pos, side="left"):
    return {"read": read, "contig": contig, "pos": pos, "genome_side": side}


class TestClustering:
    def test_nearby_junctions_merge(self):
        clusters = cluster(
            [junction("a", "1", 1000), junction("b", "1", 1030)], window=50
        )
        assert len(clusters) == 1

    def test_distant_junctions_stay_apart(self):
        clusters = cluster(
            [junction("a", "1", 1000), junction("b", "1", 5000)], window=50
        )
        assert len(clusters) == 2

    def test_sides_are_not_merged(self):
        clusters = cluster(
            [junction("a", "1", 1000), junction("b", "1", 1000, "right")], window=50
        )
        assert len(clusters) == 2

    def test_both_ends_of_one_insertion_share_a_site(self):
        left = [junction("a", "1", 1000, "left")]
        right = [junction("a", "1", 1005, "right")]
        assert len(set(group_into_sites([left, right], distance=1000))) == 1

    def test_far_apart_clusters_are_separate_sites(self):
        left = [junction("a", "1", 1000, "left")]
        right = [junction("b", "1", 900000, "right")]
        assert len(set(group_into_sites([left, right], distance=1000))) == 2
