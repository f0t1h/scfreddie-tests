// Regression tests for audit/REVIEW_baseline.md F1/F3 (exon-less reads) and F2 (--no-snap-splice-sites
// ignored for merged isoforms).
#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <unistd.h>

#include <doctest/doctest.h>

#include "celltypes.hpp"
#include "gtf.hpp"
#include "isoforms.hpp"
#include "solver.hpp"

using namespace freddie;

namespace {

Read mk(const std::string& name, const std::vector<std::pair<int32_t, int32_t>>& ex, uint32_t ct = 0) {
    Read r;
    r.name = name;
    r.ct_set = ct;
    for (auto [s, e] : ex) r.exons.push_back(PairedInterval{{0, 0}, {s, e}});
    return r;
}

CellTypeTable two_types() {
    const auto tsv = std::filesystem::temp_directory_path() / ("review_ct_" + std::to_string(::getpid()) + ".tsv");
    { std::ofstream o(tsv); o << "ra\tta\nrb\ttb\n"; }
    CellTypeTable cts = CellTypeTable::load(tsv);
    std::filesystem::remove(tsv);
    return cts;
}

}  // namespace

TEST_CASE("F1/F3: reads whose exons are all popped are unassigned, never an isoform without exons") {
    // Three identical reads with 3-bp exons: canonization pops both exon columns, so the
    // reads have no exonic column. They used to form an isoform with no exons.
    Tint t;
    t.contig = "c";
    for (int i = 0; i < 3; ++i) t.reads.push_back(mk("d" + std::to_string(i), {{0, 3}, {24, 27}}));
    const CellTypeTable cts = two_types();
    const auto solver = make_solver(SolverKind::highs);
    PeelStats st;
    const std::vector<Isoform> isos = get_isoforms(t, IsoformParams{}, *solver, cts, st);
    CHECK(isos.empty());
    CHECK(st.exonless_reads == 3);
}

TEST_CASE("F1: the GTF writer reports an isoform without exons instead of dereferencing it") {
    Tint t;
    t.contig = "c";
    Isoform iso;
    std::string out;
    CHECK_THROWS_AS(append_gtf(out, t, iso), std::logic_error);
}

TEST_CASE("F2: merged truncated isoforms keep canonical splice sites when snapping is off") {
    // 3 full-length reads (type ta, donor 400) and 7 truncated reads (type tb, donors 402/404).
    // The cell-type rows keep the two types in separate rounds; merge_truncated then folds the
    // truncated isoform into the full one. With snapping off the donor must stay canonical (400).
    const CellTypeTable cts = two_types();
    const uint32_t ta = cts.set_of("ra"), tb = cts.set_of("rb");
    Tint t;
    t.contig = "c";
    for (int i = 0; i < 3; ++i) t.reads.push_back(mk("a" + std::to_string(i), {{100, 200}, {300, 400}, {500, 600}}, ta));
    for (int i = 0; i < 3; ++i) t.reads.push_back(mk("b" + std::to_string(i), {{300, 402}, {500, 600}}, tb));
    for (int i = 0; i < 4; ++i) t.reads.push_back(mk("c" + std::to_string(i), {{300, 404}, {500, 600}}, tb));
    const auto solver = make_solver(SolverKind::highs);
    IsoformParams p;
    p.snap_splice_sites = false;
    p.merge_truncated = true;
    PeelStats st;
    const std::vector<Isoform> isos = get_isoforms(t, p, *solver, cts, st);
    REQUIRE(isos.size() == 1);
    REQUIRE(isos[0].read_pos.size() == 10);
    REQUIRE(isos[0].exons.size() == 3);
    CHECK(isos[0].exons[1].iv.end == 400);
}
