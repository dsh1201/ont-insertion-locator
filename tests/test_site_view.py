"""Unit tests for placing a site's reads on the genome for the site figure."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from ont_insertion_locator.blocks import CONSTRUCT, GENOME, Block  # noqa: E402
from ont_insertion_locator.junctions import Layout  # noqa: E402
from ont_insertion_locator.plot import _ticks  # noqa: E402
from ont_insertion_locator.sam import Alignment  # noqa: E402
from ont_insertion_locator.site_view import (  # noqa: E402
    FEATURE,
    FLANK,
    INSERT,
    LEFT,
    OTHER_GENOME,
    RIGHT,
    build_site_view,
    order_reads,
    site_windows,
)

FLANK_BP = 3000


def aln(qstart, qend, rname, rstart, rend, strand="+", qlen=5000):
    return Alignment(
        qname="r",
        qlen=qlen,
        rname=rname,
        rstart=rstart,
        rend=rend,
        qstart=qstart,
        qend=qend,
        strand=strand,
        mapq=60,
        identity=0.99,
        secondary=False,
    )


def genome(qstart, qend, rstart, rend, strand="+", contig="1"):
    return Block(GENOME, aln(qstart, qend, contig, rstart, rend, strand))


def construct(qstart, qend, strand="+"):
    return Block(CONSTRUCT, aln(qstart, qend, "construct", 0, qend - qstart, strand))


def feature(qstart, qend, strand="+"):
    return {
        "name": "payload",
        "role": "payload",
        "anchor": False,
        "qstart": qstart,
        "qend": qend,
        "strand": strand,
        "kept": True,
    }


def junction(side, strand, read_position, gap=0):
    return {
        "genome_side": side,
        "genome_strand": strand,
        "read_position": read_position,
        "read_gap": gap,
    }


def layout(name, blocks, features=(), junctions=(), length=5000):
    return Layout(
        name,
        length,
        blocks=sorted(blocks, key=lambda b: b.start),
        features=list(features),
        junctions=list(junctions),
    )


def breakpoint(ident, side, pos):
    return {
        "breakpoint_id": ident,
        "contig": "1",
        "pos": pos,
        "pos_min": pos,
        "pos_max": pos,
        "genome_side": side,
        "contig_length": 1_000_000,
    }


# One insertion between genome bases 10,000 and 10,001: the left flank ends at
# boundary 10,000 and the right flank starts there.
SITE = [breakpoint(1, "left", 10_000), breakpoint(2, "right", 10_001)]


def spanning(name="r", ids="1;2", copies=1):
    return {name: {"breakpoint_ids": ids, "spans_insertion": "yes", "n_units": copies}}


def forward_read(name="r"):
    """Left flank, a 3 kb insert, right flank, read along the genome's + strand."""
    return layout(
        name,
        [
            genome(0, 1000, 9000, 10_000),
            construct(1000, 4000),
            genome(4000, 5000, 10_000, 11_000),
        ],
        [feature(1000, 4000, "+")],
        [junction("left", "+", 1000), junction("right", "+", 4000)],
    )


def reverse_read(name="r"):
    """The same molecule as `forward_read`, sequenced from the other strand."""
    return layout(
        name,
        [
            genome(0, 1000, 10_000, 11_000, "-"),
            construct(1000, 4000, "-"),
            genome(4000, 5000, 9000, 10_000, "-"),
        ],
        [feature(1000, 4000, "-")],
        [junction("right", "-", 1000), junction("left", "-", 4000)],
    )


def drawn(row, kind):
    return [(p.panel, p.start, p.end) for p in row.pieces if p.kind == kind]


class TestWindows:
    def test_each_side_reaches_flank_bp_past_its_outermost_breakpoint(self):
        windows = site_windows(SITE, FLANK_BP)
        pad = FLANK_BP // 20
        assert (windows[LEFT].start, windows[LEFT].end) == (7000, 10_000 + pad)
        assert (windows[RIGHT].start, windows[RIGHT].end) == (10_000 - pad, 13_000)

    def test_a_side_without_breakpoints_gets_no_panel(self):
        view = build_site_view(SITE[:1], [], {}, FLANK_BP, 40)
        assert view.panels == [LEFT, INSERT]

    def test_guides_sit_on_the_genome_boundary_of_each_breakpoint(self):
        view = build_site_view(SITE, [], {}, FLANK_BP, 40)
        assert sorted(view.guides) == [(LEFT, 10_000.0, 1), (RIGHT, 10_000.0, 2)]


class TestDistantBreakpoints:
    """A chimeric read can tie a breakpoint megabases away into the same site."""

    FAR = breakpoint(9, "left", 26_000_000)

    def rows(self):
        near = dict(breakpoint(1, "left", 10_000), n_reads=21)
        far = dict(self.FAR, n_reads=1)
        return [near, dict(breakpoint(2, "right", 10_001), n_reads=17), far]

    def test_the_window_covers_the_supported_cluster_not_the_far_outlier(self):
        windows = site_windows(self.rows(), FLANK_BP)
        assert (windows[LEFT].start, windows[LEFT].end) == (7000, 10_000 + FLANK_BP // 20)

    def test_the_best_supported_run_wins_wherever_it_lies(self):
        rows = self.rows()
        rows[0]["n_reads"], rows[2]["n_reads"] = 1, 5
        windows = site_windows(rows, FLANK_BP)
        assert windows[LEFT].start == 26_000_000 - FLANK_BP

    def test_the_outlier_has_no_guide_and_is_listed_as_apart(self):
        view = build_site_view(self.rows(), [], {}, FLANK_BP, 40)
        assert sorted(g[2] for g in view.guides) == [1, 2]
        assert [r["breakpoint_id"] for r in view.apart] == [9]

    def test_breakpoints_within_a_flank_of_each_other_share_one_window(self):
        rows = [
            dict(breakpoint(1, "left", 10_000), n_reads=3),
            dict(breakpoint(3, "left", 11_500), n_reads=2),
        ]
        windows = site_windows(rows, FLANK_BP)
        assert windows[LEFT].start == 7000
        assert windows[LEFT].end == 11_500 + FLANK_BP // 20


class TestPlacement:
    def test_flanks_sit_at_their_genome_positions(self):
        view = build_site_view(SITE, [forward_read()], spanning(), FLANK_BP, 40)
        (row,) = view.rows
        assert drawn(row, FLANK) == [(LEFT, 9000, 10_000), (RIGHT, 10_000, 11_000)]
        assert drawn(row, FEATURE) == [(INSERT, 0, 3000)]
        assert view.insert_width == 3000
        assert (INSERT, 0, 3000) in row.backbones
        assert sorted(row.junctions) == [(LEFT, 10_000.0), (RIGHT, 10_000.0)]

    def test_a_reverse_read_is_turned_to_the_genome_forward_strand(self):
        forward = build_site_view(SITE, [forward_read()], spanning(), FLANK_BP, 40).rows[0]
        reverse = build_site_view(SITE, [reverse_read()], spanning(), FLANK_BP, 40).rows[0]
        assert reverse.flipped and not forward.flipped
        assert sorted(drawn(reverse, FLANK)) == sorted(drawn(forward, FLANK))
        assert drawn(reverse, FEATURE) == drawn(forward, FEATURE)
        assert sorted(reverse.junctions) == sorted(forward.junctions)

    def test_feature_direction_is_relative_to_the_genome(self):
        reverse = build_site_view(SITE, [reverse_read()], spanning(), FLANK_BP, 40).rows[0]
        (piece,) = [p for p in reverse.pieces if p.kind == FEATURE]
        # Construct and genome were both reverse on the read: same orientation.
        assert piece.direction == "+"

    def test_a_read_without_left_flank_ends_its_insert_at_the_right_edge(self):
        right_only = layout(
            "b",
            [construct(0, 2000), genome(2000, 5000, 10_000, 13_000)],
            [feature(0, 2000)],
            [junction("right", "+", 2000)],
        )
        summaries = {**spanning("a"), "b": {"breakpoint_ids": "2"}}
        view = build_site_view(
            SITE, [forward_read("a"), right_only], summaries, FLANK_BP, 40
        )
        row = next(r for r in view.rows if r.read == "b")
        assert view.insert_width == 3000
        assert drawn(row, FEATURE) == [(INSERT, 1000, 3000)]
        assert (INSERT, 1000, 3000) in row.backbones
        assert not [p for p in row.pieces if p.panel == LEFT]


class TestOtherGenome:
    def test_genome_between_construct_copies_is_drawn_inside_the_insert(self):
        read = layout(
            "r",
            [
                genome(0, 1000, 9000, 10_000),
                construct(1000, 2000),
                genome(2000, 2500, 500, 1000, contig="5"),
                construct(2500, 3500),
                genome(3500, 4500, 10_000, 11_000),
            ],
        )
        row = build_site_view(SITE, [read], spanning(), FLANK_BP, 40).rows[0]
        (piece,) = [p for p in row.pieces if p.kind == OTHER_GENOME]
        assert (piece.panel, piece.start, piece.end) == (INSERT, 1000, 1500)
        assert piece.label == "5:501"
        assert drawn(row, FLANK) == [(LEFT, 9000, 10_000), (RIGHT, 10_000, 11_000)]

    def test_a_flank_split_into_several_blocks_stays_in_its_panel(self):
        read = layout(
            "r",
            [
                genome(0, 1000, 9000, 10_000),
                construct(1000, 4000),
                genome(4000, 4500, 10_000, 10_500),
                genome(4600, 5000, 10_800, 11_200),
            ],
        )
        row = build_site_view(SITE, [read], spanning(), FLANK_BP, 40).rows[0]
        assert drawn(row, OTHER_GENOME) == []
        assert (RIGHT, 10_000, 10_500) in drawn(row, FLANK)
        assert (RIGHT, 10_800, 11_200) in drawn(row, FLANK)
        assert (RIGHT, 10_000, 11_200) in row.backbones


class TestClipping:
    def test_a_flank_past_the_window_is_cut_at_its_edge(self):
        read = layout(
            "r",
            [genome(0, 5000, 5000, 10_000), construct(5000, 8000)],
            length=8000,
        )
        row = build_site_view(SITE, [read], spanning(), FLANK_BP, 40).rows[0]
        (piece,) = [p for p in row.pieces if p.kind == FLANK]
        assert (piece.start, piece.end, piece.clipped) == (7000, 10_000, True)

    def test_a_read_moving_elsewhere_past_its_flank_is_marked(self):
        read = layout(
            "r",
            [
                genome(0, 1000, 9000, 10_000),
                construct(1000, 4000),
                genome(4000, 4300, 10_000, 10_300),
                genome(4300, 5000, 100, 800, contig="6"),
            ],
        )
        row = build_site_view(SITE, [read], spanning(), FLANK_BP, 40).rows[0]
        right = [p for p in row.pieces if p.panel == RIGHT]
        assert [(p.start, p.end, p.clipped) for p in right] == [(10_000, 10_300, True)]
        assert drawn(row, OTHER_GENOME) == []


class TestOrdering:
    def test_reads_are_grouped_by_the_breakpoints_they_support(self):
        site = SITE + [breakpoint(3, "left", 10_500)]
        summaries = {
            "a": {"breakpoint_ids": "1;2", "spans_insertion": "yes", "n_units": 1},
            "c": {"breakpoint_ids": "1;2", "spans_insertion": "yes", "n_units": 2},
            "b": {"breakpoint_ids": "3;2", "spans_insertion": "yes", "n_units": 1},
            "e": {"breakpoint_ids": "2;3", "spans_insertion": "yes", "n_units": 1},
            "f": {"breakpoint_ids": "3;2", "spans_insertion": "yes", "n_units": 1},
            "d": {"breakpoint_ids": "1", "spans_insertion": "no", "n_units": 3},
        }
        layouts = [Layout(name, 100) for name in "abcdef"]
        ordered = order_reads(layouts, summaries, site)
        assert [l.read for l, _ in ordered] == ["b", "e", "f", "c", "a", "d"]
        assert [g for _, g in ordered] == [(2, 3)] * 3 + [(1, 2)] * 2 + [(1,)]

    def test_reads_past_the_limit_are_counted_not_drawn(self):
        layouts = [forward_read(n) for n in "abc"]
        summaries = {n: spanning(n)[n] for n in "abc"}
        view = build_site_view(SITE, layouts, summaries, FLANK_BP, 2)
        assert (len(view.rows), view.hidden) == (2, 1)


class TestTicks:
    def test_a_narrow_genome_panel_gets_few_labels(self):
        ticks = _ticks(55_089_427, 55_092_577, 1.2, inset=True)
        assert 1 <= len(ticks) <= 1

    def test_tick_labels_are_spaced_at_least_a_label_apart(self):
        lo, hi, inches = 11_251_552, 11_255_206, 2.2
        ticks = _ticks(lo, hi, inches, inset=True)
        label = len(f"{hi:,}") * 0.06
        gaps = [b - a for a, b in zip(ticks, ticks[1:])]
        assert ticks and all(g / (hi - lo) * inches > label for g in gaps)

    def test_inset_ticks_stay_clear_of_the_panel_edges(self):
        lo, hi = 89_316_909, 89_320_059
        ticks = _ticks(lo, hi, 4.0, inset=True)
        assert ticks and all(lo + 200 < t < hi - 200 for t in ticks)
