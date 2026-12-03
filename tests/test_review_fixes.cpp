// Regression tests for audit/REVIEW_baseline.md F1/F3 (exon-less reads), and the "NA"
// cell type of an isoform.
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
    CHECK_THROWS_AS(append_gtf(out, t, iso, "c_0", "c_0_0", std::nullopt), std::logic_error);
}

TEST_CASE("make_isoform lists NA only when one of its reads has no cell type") {
    const CellTypeTable cts = two_types();
    Tint t;
    t.contig = "c";
    t.reads = {mk("ra", {{100, 200}}, cts.set_of("ra")), mk("rb", {{100, 200}}, cts.set_of("rb")),
               mk("rx", {{100, 200}})};
    using Names = std::vector<std::string_view>;
    CHECK(make_isoform(t, {0, 1}, 0, cts).cell_types == Names{"ta", "tb"});
    CHECK(make_isoform(t, {0, 1, 2}, 0, cts).cell_types == Names{"NA", "ta", "tb"});
    CHECK(make_isoform(t, {2}, 0, cts).cell_types == Names{"NA"});
}
