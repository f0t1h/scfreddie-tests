// Short overhangs (default; Python's extend under --legacy): CanonMatrix::extend must not
// grow a read's few bases of overhang into a whole intron column that other reads splice out.
//
// Reads (one tint, + strand):
//   S x3  [100,200) [300,400)   spliced: intron [200,300)
//   R x1  [100,400)             unspliced: exonic over the intron
//   O x1  [295,400)             aligned 5 bp into the intron, then exon 2
// The constructor cuts [200,300) at 295. Python's extend (after pop(0)) grows O from
// the 5-bp column [295,300) into [200,295): S is intronic on both columns, so it does
// not block, and R makes [200,295) exonic. compress then merges the two columns and O
// is exonic over the whole 100-bp intron, so it cannot join S's isoform.
#include <string>
#include <utility>
#include <vector>

#include <doctest/doctest.h>

#include "canon_matrix.hpp"
#include "celltypes.hpp"
#include "isoforms.hpp"
#include "solver.hpp"

using namespace freddie;

namespace {

Read mk(const std::string& name, const std::vector<std::pair<int32_t, int32_t>>& ex) {
    Read r;
    r.name = name;
    r.strand = '+';
    for (auto [s, e] : ex) r.exons.push_back(PairedInterval{{0, 0}, {s, e}});
    return r;
}

Tint overhang_tint() {
    Tint t;
    t.contig = "c";
    for (int i = 0; i < 3; ++i) t.reads.push_back(mk("s" + std::to_string(i), {{100, 200}, {300, 400}}));
    t.reads.push_back(mk("r", {{100, 400}}));
    t.reads.push_back(mk("o", {{295, 400}}));
    return t;
}

std::vector<std::string> rows(const CanonMatrix& cm) {
    std::vector<std::string> r;
    for (size_t i = 0; i < cm.n_reads(); ++i) {
        std::string s;
        for (size_t j = 0; j < cm.n_intervals(); ++j) s += static_cast<char>('0' + static_cast<int>(cm.at(i, j)));
        r.push_back(s);
    }
    return r;
}

std::vector<std::pair<int32_t, int32_t>> ivs(const CanonMatrix& cm) {
    std::vector<std::pair<int32_t, int32_t>> out;
    for (size_t j = 0; j < cm.n_intervals(); ++j) out.emplace_back(cm.interval(j).start, cm.interval(j).end);
    return out;
}

const std::vector<std::pair<int32_t, int32_t>> kColumns = {{100, 200}, {200, 300}, {300, 400}};

}  // namespace

TEST_CASE("keep_short_overhangs: a 5-bp intron overhang is not grown over the intron") {
    const Tint t = overhang_tint();
    const CanonMatrix cm = CanonMatrix::canonize(t.reads, Overhangs::keep_short);
    CHECK(ivs(cm) == kColumns);
    // States: 0 unaln, 1 intron, 3 exon. Only O's row differs from the default.
    CHECK(rows(cm) == std::vector<std::string>{"313", "313", "313", "333", "003"});
}

TEST_CASE("keep_short_overhangs off: Python's extension (Python behaviour)") {
    const Tint t = overhang_tint();
    const CanonMatrix cm = CanonMatrix::canonize(t.reads, Overhangs::python);
    CHECK(ivs(cm) == kColumns);
    CHECK(rows(cm) == std::vector<std::string>{"313", "313", "313", "333", "033"});
}

TEST_CASE("keep_short_overhangs: the overhang read joins the spliced isoform") {
    const Tint t = overhang_tint();
    const CellTypeTable cts;
    const auto solver = make_solver(SolverKind::highs);
    PeelStats st;
    const std::vector<Isoform> isos = get_isoforms(t, IsoformParams{}, Mode::current, *solver, cts, st);
    REQUIRE(isos.size() == 1);
    CHECK(isos[0].read_pos == std::vector<uint32_t>{0, 1, 2, 4});   // S x3 and O
    REQUIRE(isos[0].exons.size() == 2);
    CHECK(isos[0].exons[0].iv == Interval{100, 200});
    CHECK(isos[0].exons[1].iv == Interval{300, 400});
    CHECK(st.end_reads == 1);   // R alone
}

TEST_CASE("keep_short_overhangs: --legacy leaves the overhang read unassigned (Python behaviour)") {
    const Tint t = overhang_tint();
    const CellTypeTable cts;
    const auto solver = make_solver(SolverKind::highs);
    PeelStats st;
    const std::vector<Isoform> isos = get_isoforms(t, IsoformParams{}, Mode::legacy, *solver, cts, st);
    REQUIRE(isos.size() == 1);
    CHECK(isos[0].read_pos == std::vector<uint32_t>{0, 1, 2});
    REQUIRE(isos[0].exons.size() == 2);
    CHECK(isos[0].exons[0].iv == Interval{100, 200});
    CHECK(isos[0].exons[1].iv == Interval{300, 400});
    CHECK(st.end_reads == 2);   // R and O
}
