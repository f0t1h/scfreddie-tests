// Capped rounds: in a round over --max-ilp-nonzeros, the reads set aside from the
// heaviest-groups ILP are decided by further ILPs (the isoform found as one forced row,
// set-aside reads packed by cell line).
//
// Scene: three exons 100-200, 300-400, 500-600. The isoform's reads are full length,
// from cell lines ta and tc (6 each). Cell line tb (and tf in the tree case) has 3
// reads over exons 1-2 and 3 over exons 2-3: each half alone leaves the isoform's
// third or first exon uncovered by tb, so the ILP's cell-line coverage rows accept
// tb's reads only together. The cap is derived from the scene's own ILP sizes so
// the round is capped and the heaviest-groups ILP holds the ta/tc reads only.
#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include <unistd.h>

#include <doctest/doctest.h>

#include "canon_matrix.hpp"
#include "celltypes.hpp"
#include "ilp_builder.hpp"
#include "isoforms.hpp"
#include "solver.hpp"

using namespace freddie;

namespace {

using Exons = std::vector<std::pair<int32_t, int32_t>>;
const Exons kFull = {{100, 200}, {300, 400}, {500, 600}};
const Exons kLeft = {{100, 200}, {300, 400}};
const Exons kRight = {{300, 400}, {500, 600}};

// "iso" carries the isoform's two cell lines together: a read of that set stands in
// for the isoform collapsed into one row when measuring ILP sizes below.
CellTypeTable cell_lines() {
    const auto tsv = std::filesystem::temp_directory_path() / std::format("resolve_ct_{}.tsv", ::getpid());
    { std::ofstream o(tsv); o << "a\tta\nc\ttc\nb\ttb\nf\ttf\niso\tta,tc\n"; }
    CellTypeTable cts = CellTypeTable::load(tsv);
    std::filesystem::remove(tsv);
    return cts;
}

Read mk(const std::string& name, const Exons& ex, uint32_t ct) {
    Read r;
    r.name = name;
    r.ct_set = ct;
    for (auto [s, e] : ex) r.exons.push_back(PairedInterval{{0, 0}, {s, e}});
    return r;
}

void add(Tint& t, const std::string& prefix, int n, const Exons& ex, uint32_t ct) {
    for (int i = 0; i < n; ++i) t.reads.push_back(mk(prefix + std::to_string(i), ex, ct));
}

// The isoform's reads (ta, tc), then each listed cell line's two halves.
Tint scene(const CellTypeTable& cts, const std::vector<std::string>& joint_lines) {
    Tint t;
    t.contig = "c";
    add(t, "a", 6, kFull, cts.set_of("a"));
    add(t, "c", 6, kFull, cts.set_of("c"));
    for (const std::string& l : joint_lines) {
        add(t, l + "L", 3, kLeft, cts.set_of(l));
        add(t, l + "R", 3, kRight, cts.set_of(l));
    }
    return t;
}

// Nonzeros of the ILP over `reads` (one round, all of them).
size_t nonzeros(const std::vector<Read>& reads, const CellTypeTable& cts) {
    std::vector<uint32_t> pos(reads.size()), ct;
    for (uint32_t i = 0; i < reads.size(); ++i) {
        pos[i] = i;
        ct.push_back(reads[i].ct_set);
    }
    return ilp_nonzeros(IlpRows::from(CanonMatrix::canonize(reads, pos), ct), cts, IlpParams{});
}

// Reads of `t` whose name starts with one of `prefixes`.
std::vector<Read> pick(const Tint& t, const std::vector<std::string>& prefixes) {
    std::vector<Read> out;
    for (const Read& r : t.reads) {
        for (const std::string& p : prefixes) {
            if (r.name.starts_with(p)) {
                out.push_back(r);
                break;
            }
        }
    }
    return out;
}

// The isoform collapsed into one row (one read of the set {ta, tc}) plus `reads`.
std::vector<Read> with_isoform_row(const CellTypeTable& cts, std::vector<Read> reads) {
    reads.insert(reads.begin(), mk("iso", kFull, cts.set_of("iso")));
    return reads;
}

struct Outcome {
    std::vector<Isoform> isos;
    PeelStats st;
};

Outcome run(const Tint& t, const CellTypeTable& cts, size_t cap) {
    IsoformParams p;
    p.max_ilp_nonzeros = cap;
    const auto solver = make_solver(SolverKind::highs);
    Outcome o;
    o.isos = get_isoforms(t, p, *solver, cts, o.st);
    return o;
}

std::vector<std::string> names(const Tint& t, const Isoform& iso) {
    std::vector<std::string> out;
    for (const uint32_t p : iso.read_pos) out.push_back(t.reads[p].name);
    std::ranges::sort(out);
    return out;
}

size_t count_prefix(const std::vector<std::string>& v, const std::string& prefix) {
    return static_cast<size_t>(std::ranges::count_if(v, [&](const std::string& s) { return s.starts_with(prefix); }));
}

std::vector<std::pair<int32_t, int32_t>> exons_of(const Isoform& iso) {
    std::vector<std::pair<int32_t, int32_t>> out;
    for (const ExonSupport& e : iso.exons) out.emplace_back(e.iv.start, e.iv.end);
    return out;
}

// Same isoforms (exons and read names) in the same order.
void check_same(const Tint& t, const std::vector<Isoform>& a, const std::vector<Isoform>& b) {
    REQUIRE(a.size() == b.size());
    for (size_t i = 0; i < a.size(); ++i) {
        CHECK(exons_of(a[i]) == exons_of(b[i]));
        CHECK(names(t, a[i]) == names(t, b[i]));
    }
}

// HiGHS, but without a solution for the ILPs that decide set-aside reads (those whose
// first start column, the isoform row, is forced to 1).
class NoFollowUp final : public Solver {
public:
    SolveResult solve(IlpModel model, const SolveOptions& opts) override {
        if (model.col_lb[static_cast<size_t>(model.start_idx.front())] == 1.0) return {};
        return highs_->solve(std::move(model), opts);
    }

private:
    std::unique_ptr<Solver> highs_ = make_solver(SolverKind::highs);
};

}  // namespace

TEST_CASE("resolve-capped: a cell line whose reads cover the isoform only together joins it") {
    const CellTypeTable cts = cell_lines();
    const Tint t = scene(cts, {"b"});
    // The cap fits the isoform's own reads and the isoform row with all of tb's reads,
    // but not the whole round, nor the isoform's reads with one tb half (so the
    // heaviest-groups ILP holds ta/tc only).
    const size_t cap = std::max(nonzeros(pick(t, {"a", "c"}), cts), nonzeros(with_isoform_row(cts, pick(t, {"b"})), cts));
    REQUIRE(nonzeros(t.reads, cts) > cap);
    REQUIRE(nonzeros(pick(t, {"a", "c", "bL"}), cts) > cap);

    const Outcome on = run(t, cts, cap);
    REQUIRE(on.st.capped >= 1);
    REQUIRE(!on.isos.empty());
    const std::vector<std::string> on0 = names(t, on.isos[0]);
    CHECK(count_prefix(on0, "a") == 6);
    CHECK(count_prefix(on0, "c") == 6);
    CHECK(count_prefix(on0, "b") == 6);   // both halves of tb joined together
    CHECK(on.isos.size() == 1);
    CHECK(exons_of(on.isos[0]) == kFull);   // the isoform's shape is the full-length one
    CHECK(on.st.resolve_ilps == 1);         // fits the cap in one ILP
    CHECK(on.st.split_cell_lines == 0);
}

TEST_CASE("resolve-capped: an ILP for set-aside reads without a solution adds none, is counted and warned about") {
    const CellTypeTable cts = cell_lines();
    Tint t = scene(cts, {"b"});
    t.tid = 3;
    const size_t cap = std::max(nonzeros(pick(t, {"a", "c"}), cts), nonzeros(with_isoform_row(cts, pick(t, {"b"})), cts));
    IsoformParams p;
    p.max_ilp_nonzeros = cap;
    NoFollowUp solver;
    PeelStats st;
    std::ostringstream err;
    std::streambuf* const cerr_buf = std::cerr.rdbuf(err.rdbuf());
    const std::vector<Isoform> isos = get_isoforms(t, p, solver, cts, st);
    std::cerr.rdbuf(cerr_buf);

    REQUIRE(!isos.empty());
    const std::vector<std::string> first = names(t, isos[0]);
    CHECK(first.size() == 12);
    CHECK(count_prefix(first, "b") == 0);
    CHECK(st.resolve_ilps >= 1);
    CHECK(st.resolve_no_solution == st.resolve_ilps);
    CHECK(st.reads_added == 0);
    CHECK(st.no_solution == 0);
    CHECK(err.str() == std::format("[freddie] warning: contig c tint 3 (18 reads): 0 ILP rounds stopped at the time "
                                   "limit no better than their start and were solved again with the cap halved (0 "
                                   "settled by a smaller ILP, 0 ended on one read group; 0 more ILPs; cap now {} "
                                   "nonzeros); 0 ILP rounds without a solution took their start (the heaviest read "
                                   "group alone as the isoform); 0 ILPs deciding set-aside reads of capped rounds "
                                   "stopped no better than their start and {} had no solution, adding none; 0 reads "
                                   "left unassigned by a tint ended early\n",
                                   cap, st.resolve_ilps));
}

TEST_CASE("resolve-capped: half of a cell line's reads alone does not join") {
    // Without the right half, tb cannot cover exon 3: the forced isoform row keeps
    // exon 3, so the ILP recycles tb's left half rather than break coverage.
    const CellTypeTable cts = cell_lines();
    Tint t = scene(cts, {});
    add(t, "bL", 3, kLeft, cts.set_of("b"));
    const size_t cap = std::max(nonzeros(pick(t, {"a", "c"}), cts), nonzeros(with_isoform_row(cts, pick(t, {"b"})), cts));
    REQUIRE(nonzeros(t.reads, cts) > cap);

    const Outcome on = run(t, cts, cap);
    REQUIRE(on.st.capped >= 1);
    REQUIRE(!on.isos.empty());
    const std::vector<std::string> on0 = names(t, on.isos[0]);
    CHECK(on0.size() == 12);
    CHECK(count_prefix(on0, "b") == 0);
    CHECK(on.st.resolve_ilps == 1);
    CHECK(on.st.reads_added == 0);
    check_same(t, on.isos, run(t, cts, 0).isos);   // the uncapped ILP does not take them either
}

TEST_CASE("resolve-capped: the final isoform equals the uncapped ILP's") {
    const CellTypeTable cts = cell_lines();
    const Tint t = scene(cts, {"b"});
    const size_t cap = std::max(nonzeros(pick(t, {"a", "c"}), cts), nonzeros(with_isoform_row(cts, pick(t, {"b"})), cts));
    const Outcome full = run(t, cts, 0);
    REQUIRE(full.st.capped == 0);
    const Outcome on = run(t, cts, cap);
    REQUIRE(on.st.capped >= 1);
    check_same(t, on.isos, full.isos);
}

TEST_CASE("resolve-capped: two cell lines over the cap are decided in subsets, then settled") {
    // tb and tf each fit with the isoform row, both together do not: they go to two
    // subset ILPs, which both accept all their reads; their union is still over the cap,
    // so the subsets are settled one after the other (tf with the isoform and tb).
    const CellTypeTable cts = cell_lines();
    const Tint t = scene(cts, {"b", "f"});
    const size_t cap = std::max({nonzeros(pick(t, {"a", "c"}), cts), nonzeros(with_isoform_row(cts, pick(t, {"b"})), cts),
                                 nonzeros(with_isoform_row(cts, pick(t, {"f"})), cts)});
    REQUIRE(nonzeros(with_isoform_row(cts, pick(t, {"b", "f"})), cts) > cap);
    REQUIRE(nonzeros(pick(t, {"a", "c", "bL"}), cts) > cap);

    const Outcome on = run(t, cts, cap);
    REQUIRE(on.st.capped >= 1);
    REQUIRE(!on.isos.empty());
    const std::vector<std::string> on0 = names(t, on.isos[0]);
    CHECK(on0.size() == 24);
    CHECK(count_prefix(on0, "b") == 6);
    CHECK(count_prefix(on0, "f") == 6);
    CHECK(on.st.resolve_ilps == 3);   // two subsets, then tf settled after tb
    CHECK(on.st.split_cell_lines == 0);
    check_same(t, on.isos, run(t, cts, 0).isos);
}

TEST_CASE("resolve-capped: a cell line too big for one subset is split and counted") {
    // The cap fits the isoform row with either tb half but not with both, so tb's
    // groups land in two subsets; neither half covers the isoform alone, so tb is
    // missed (the limit of the reduction) and the split is counted.
    const CellTypeTable cts = cell_lines();
    const Tint t = scene(cts, {"b"});
    const size_t cap = std::max({nonzeros(pick(t, {"a", "c"}), cts), nonzeros(with_isoform_row(cts, pick(t, {"bL"})), cts),
                                 nonzeros(with_isoform_row(cts, pick(t, {"bR"})), cts)});
    REQUIRE(nonzeros(with_isoform_row(cts, pick(t, {"b"})), cts) > cap);
    REQUIRE(nonzeros(pick(t, {"a", "c", "bL"}), cts) > cap);

    const Outcome on = run(t, cts, cap);
    REQUIRE(on.st.capped >= 1);
    REQUIRE(!on.isos.empty());
    CHECK(count_prefix(names(t, on.isos[0]), "b") == 0);
    CHECK(on.st.split_cell_lines == 1);
    CHECK(on.st.resolve_ilps == 2);
}
