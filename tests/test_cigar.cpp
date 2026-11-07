#include <doctest/doctest.h>

#include <cstdint>
#include <initializer_list>
#include <span>
#include <stdexcept>
#include <vector>

#include "cigar.hpp"

using freddie::CigarClass;
using freddie::CigarOp;
using freddie::Interval;
using freddie::PairedInterval;
using freddie::canonize_cigar;
using freddie::cigar_query_length;
using freddie::exon_intervals;

namespace {

using O = CigarClass;

// Pack a SAM CIGAR op (htslib codes: M=0 I=1 D=2 N=3 S=4 H=5 P=6 ==7 X=8).
constexpr uint32_t op(uint32_t code, int32_t len) {
    return (static_cast<uint32_t>(len) << 4) | code;
}

std::vector<CigarOp> canon(std::initializer_list<uint32_t> ops) {
    std::vector<CigarOp> out;
    canonize_cigar(std::span<const uint32_t>(ops.begin(), ops.size()), out);
    return out;
}

std::vector<CigarOp> with(O cls, int32_t len) { return {{cls, len}}; }

}  // namespace

TEST_CASE("canonize_cigar merges and orders non-both runs") {
    // 10M 20I 5D 5I 5D 10M -> both10, target10, query25, both10 (reference
    // Python value; run groups emit sorted by class: both, then target, then
    // query, so the middle D/I group becomes target before query).
    const auto out = canon({op(0, 10), op(1, 20), op(2, 5), op(1, 5),
                            op(2, 5), op(0, 10)});
    const std::vector<CigarOp> expected{{O::both, 10}, {O::target, 10},
                                        {O::query, 25}, {O::both, 10}};
    CHECK(out == expected);
    CHECK(cigar_query_length(out) == 45);  // both + query ops
}

TEST_CASE("canonize_cigar treats = and X as both") {
    const auto out = canon({op(7, 5), op(1, 2), op(8, 3)});
    const std::vector<CigarOp> expected{{O::both, 5}, {O::query, 2}, {O::both, 3}};
    CHECK(out == expected);
}

TEST_CASE("canonize_cigar drops hard clips and pads") {
    // 4H 10M 4H -> one both op; 10M 3P 5M -> merged both op.
    CHECK(canon({op(5, 4), op(0, 10), op(5, 4)}) == with(O::both, 10));
    CHECK(canon({op(0, 10), op(6, 3), op(0, 5)}) == with(O::both, 15));
    // 2H 7S 10M: hard clip dropped, soft clip stays a query op.
    const std::vector<CigarOp> expected{{O::query, 7}, {O::both, 10}};
    CHECK(canon({op(5, 2), op(4, 7), op(0, 10)}) == expected);
}

TEST_CASE("canonize_cigar throws on unknown op codes") {
    CHECK_THROWS_AS(canon({op(9, 10)}), std::runtime_error);
    CHECK_THROWS_AS(canon({op(0, 10), op(13, 4), op(0, 10)}),
                    std::runtime_error);
}

TEST_CASE("cigar_query_length sums both and query ops only") {
    CHECK(cigar_query_length(canon({op(0, 10), op(2, 3), op(0, 10)})) == 20);
    // Insertions and soft clips consume query bases; deletions do not.
    CHECK(cigar_query_length(canon({op(4, 5), op(1, 3), op(2, 40)})) == 8);
}

TEST_CASE("exon_intervals keeps small internal deletions inside one block") {
    // 10M 5D 10M with max_del 20: the deletion is not a splice; the block's
    // raw target extent includes it.
    const auto out = exon_intervals(canon({op(0, 10), op(2, 5), op(0, 10)}),
                                    100, 20);
    const std::vector<PairedInterval> expected{
        {{0, 20}, {100, 125}},
    };
    CHECK(out == expected);
}

TEST_CASE("exon_intervals splits on a long deletion or intron") {
    // 30M 100N 40M at 0-based ref start 1000 -> two exons; the intron only
    // advances the target.
    const auto out = exon_intervals(canon({op(0, 30), op(3, 100), op(0, 40)}),
                                    1000, 20);
    const std::vector<PairedInterval> expected{
        {{0, 30}, {1000, 1030}},
        {{30, 70}, {1130, 1170}},
    };
    CHECK(out == expected);

    // A deletion longer than max_del is a splice junction too.
    const auto del =
        exon_intervals(canon({op(0, 10), op(2, 21), op(0, 10)}), 500, 20);
    const std::vector<PairedInterval> del_expected{
        {{0, 10}, {500, 510}},
        {{10, 20}, {531, 541}},
    };
    CHECK(del == del_expected);

    // len == max_del is NOT a splice: single exon still, whose raw target
    // extent (10 + 20 + 10) includes the internal deletion.
    const auto boundary =
        exon_intervals(canon({op(0, 10), op(2, 20), op(0, 10)}), 500, 20);
    CHECK(boundary.size() == 1);
    CHECK(boundary[0].query == Interval{0, 20});
    CHECK(boundary[0].target == Interval{500, 540});
}

TEST_CASE("exon_intervals trims leading and trailing non-both ops") {
    // 10S 20M 5I: soft clip advances the query start, trailing insertion
    // retreats the query end; target is untouched.
    const auto out =
        exon_intervals(canon({op(4, 10), op(0, 20), op(1, 5)}), 500, 20);
    const std::vector<PairedInterval> expected{
        {{10, 30}, {500, 520}},
    };
    CHECK(out == expected);
}

TEST_CASE("exon_intervals trims per-exon after a splice") {
    // 5S 30M 100N 5I 10M 3I at 0-based ref start 1000. Canonized:
    // q5 b30 (t100 q5) b10 q3. The intron separates two exons; each exon's
    // raw range is trimmed of the non-both ops at its own edges, so the 5I
    // landing right after the intron is trimmed from the front of exon 2.
    const auto out = exon_intervals(
        canon({op(4, 5), op(0, 30), op(3, 100), op(1, 5), op(0, 10), op(1, 3)}),
        1000, 20);
    const std::vector<PairedInterval> expected{
        {{5, 35}, {1000, 1030}},
        {{40, 50}, {1130, 1140}},
    };
    CHECK(out == expected);
}

TEST_CASE("exon_intervals is empty when the CIGAR has no exonic content") {
    // A pure intron (target-only, spliced away) leaves no block...
    CHECK(exon_intervals(canon({op(3, 100)}), 10, 20).empty());
    // ...and a pure hard clip canonizes to nothing.
    CHECK(exon_intervals(canon({op(5, 2)}), 10, 20).empty());
}
