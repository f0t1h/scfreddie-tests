// Alternative splice sites (QUIRKS alt-splice-sites): two read junctions sharing one end, each
// used by --min-read-support reads, other ends within --max-correction-len: reads of one are not
// corrected onto the other. A supported alternative 3' splice site 12 bp from the main one is
// called as its own isoform (Python, --legacy, absorbs it); 3-bp donor jitter, 3' read ends
// 12 bp short of the others and 5' ends overhanging 12 bp into an intron are not split off.
#include <algorithm>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include <doctest/doctest.h>

#include "celltypes.hpp"
#include "isoforms.hpp"
#include "solver.hpp"

using namespace freddie;

namespace {

using Exons = std::vector<std::pair<int32_t, int32_t>>;

// + strand read; `tail`: polyA tail on its 3' (right) end.
Read mk(const std::string& name, const Exons& ex, bool tail = false) {
    Read r;
    r.name = name;
    if (tail) r.polya[1] = PolyA{0, 20, 0};
    for (auto [s, e] : ex) r.exons.push_back(PairedInterval{{0, 0}, {s, e}});
    return r;
}

const Exons kMain{{100, 200}, {300, 400}, {500, 600}};
const Exons kAlt{{100, 200}, {300, 400}, {512, 600}};

// 10 reads of the main isoform, 3 of them with a donor jittered 3 bp (197 instead of 200),
// and `n_alt` reads using an alternative acceptor 12 bp downstream (512 instead of 500).
// Positions: main 0-9 (jittered 7-9), alternative 10...
Tint near_sibling_tint(int n_alt) {
    Tint t;
    t.contig = "c";
    for (int i = 0; i < 7; ++i) t.reads.push_back(mk("main" + std::to_string(i), kMain));
    for (int i = 0; i < 3; ++i) t.reads.push_back(mk("jit" + std::to_string(i), {{100, 197}, {300, 400}, {500, 600}}));
    for (int i = 0; i < n_alt; ++i) t.reads.push_back(mk("alt" + std::to_string(i), kAlt));
    return t;
}

// 10 tailed reads of the main isoform, plus 3 tailed reads that differ only at a read end:
// `short_3p` ends 12 bp before the others' 3' end (polyA-side end jitter), otherwise the 5'
// end overhangs 12 bp into the first intron. Neither is a splice site.
Tint read_end_tint(bool short_3p) {
    Tint t;
    t.contig = "c";
    for (int i = 0; i < 10; ++i) t.reads.push_back(mk("main" + std::to_string(i), kMain, true));
    const Exons other = short_3p ? Exons{{100, 200}, {300, 400}, {500, 588}} : Exons{{288, 400}, {500, 600}};
    for (int i = 0; i < 3; ++i) t.reads.push_back(mk("end" + std::to_string(i), other, true));
    return t;
}

std::vector<Isoform> run(const Tint& t, bool legacy) {
    const CellTypeTable cts;
    const auto solver = make_solver(SolverKind::highs);
    PeelStats st;
    return get_isoforms(t, IsoformParams{}, legacy ? Mode::legacy : Mode::current, *solver, cts, st);
}

Exons exons_of(const Isoform& iso) {
    Exons out;
    for (const ExonSupport& e : iso.exons) out.emplace_back(e.iv.start, e.iv.end);
    return out;
}

std::vector<uint32_t> sorted_reads(const Isoform& iso) {
    std::vector<uint32_t> r(iso.read_pos);
    std::ranges::sort(r);
    return r;
}

std::vector<uint32_t> iota_vec(uint32_t a, uint32_t b) {
    std::vector<uint32_t> v;
    for (uint32_t i = a; i < b; ++i) v.push_back(i);
    return v;
}

}  // namespace

TEST_CASE("near-sibling: --legacy absorbs a supported alternative acceptor 12 bp away") {
    const std::vector<Isoform> isos = run(near_sibling_tint(3), true);
    REQUIRE(isos.size() == 1);
    CHECK(exons_of(isos[0]) == kMain);
    CHECK(sorted_reads(isos[0]) == iota_vec(0, 13));
}

TEST_CASE("near-sibling: the default calls the alternative acceptor, not the donor jitter") {
    const std::vector<Isoform> isos = run(near_sibling_tint(3), false);
    REQUIRE(isos.size() == 2);
    // The main isoform only loses the alternative reads; the 3-bp jittered donors stay in it
    // (canonization removes the 3-bp interval).
    CHECK(exons_of(isos[0]) == kMain);
    CHECK(sorted_reads(isos[0]) == iota_vec(0, 10));
    CHECK(exons_of(isos[1]) == kAlt);
    CHECK(sorted_reads(isos[1]) == iota_vec(10, 13));
}

TEST_CASE("near-sibling: an alternative acceptor below --min-read-support stays absorbed") {
    for (const bool legacy : {true, false}) {
        const std::vector<Isoform> isos = run(near_sibling_tint(2), legacy);
        REQUIRE(isos.size() == 1);
        CHECK(exons_of(isos[0]) == kMain);
        CHECK(sorted_reads(isos[0]) == iota_vec(0, 12));
    }
}

TEST_CASE("near-sibling: 3' read ends 12 bp short are not a supported site") {
    const std::vector<Isoform> isos = run(read_end_tint(true), false);
    REQUIRE(isos.size() == 1);
    CHECK(exons_of(isos[0]) == kMain);
    CHECK(sorted_reads(isos[0]) == iota_vec(0, 13));
}

TEST_CASE("near-sibling: 5' ends overhanging 12 bp into an intron are not a supported site") {
    const std::vector<Isoform> isos = run(read_end_tint(false), false);
    REQUIRE(isos.size() == 1);
    CHECK(exons_of(isos[0]) == kMain);
    CHECK(sorted_reads(isos[0]) == iota_vec(0, 13));
}
