// No per-tint isoform cap: peeling stops only when the next isoform has fewer than
// --min-read-support reads, also when the solver returns no solution.
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include <unistd.h>

#include <doctest/doctest.h>

#include "celltypes.hpp"
#include "isoforms.hpp"
#include "solver.hpp"

using namespace freddie;

namespace {

Read mk(const std::string& name, const std::vector<std::pair<int32_t, int32_t>>& ex) {
    Read r;
    r.name = name;
    for (auto [s, e] : ex) r.exons.push_back(PairedInterval{{0, 0}, {s, e}});
    return r;
}

CellTypeTable one_type() {
    const auto tsv = std::filesystem::temp_directory_path() / ("cap_ct_" + std::to_string(::getpid()) + ".tsv");
    { std::ofstream o(tsv); o << "ra\tta\n"; }
    CellTypeTable cts = CellTypeTable::load(tsv);
    std::filesystem::remove(tsv);
    return cts;
}

// One tint, 21 isoforms with 3 reads each: a shared first and last exon and one of 21
// middle exons. A read with middle exon i has an intron over every other middle exon,
// so each isoform needs its own round. Isoform i has 3 + (20 - i) reads, so peeling
// order is fixed and the last isoform has exactly --min-read-support (3) reads.
Tint twenty_one_isoforms() {
    Tint t;
    t.contig = "c";
    for (int i = 0; i < 21; ++i) {
        for (int k = 0; k < 3 + (20 - i); ++k) {
            t.reads.push_back(mk("m" + std::to_string(i) + "_" + std::to_string(k),
                                 {{0, 100}, {200 + i * 100, 250 + i * 100}, {2500, 2600}}));
        }
    }
    return t;
}

// A solver that never has a solution.
class NoSolution final : public Solver {
public:
    SolveResult solve(IlpModel, const SolveOptions&) override { return {}; }
};

struct Unsolved {
    std::vector<Isoform> isos;
    PeelStats st;
    std::string warnings;
};

// get_isoforms with NoSolution on reads without a cell line, `n[i]` of them with middle exon i.
Unsolved peel_unsolved(const std::vector<int>& n) {
    Tint t;
    t.contig = "c";
    t.tid = 7;
    for (size_t i = 0; i < n.size(); ++i) {
        const auto mid = static_cast<int32_t>(200 + i * 100);
        for (int k = 0; k < n[i]; ++k) {
            t.reads.push_back(mk("m" + std::to_string(i) + "_" + std::to_string(k), {{0, 100}, {mid, mid + 50}, {2500, 2600}}));
        }
    }
    NoSolution solver;
    Unsolved u;
    std::ostringstream err;
    std::streambuf* const cerr_buf = std::cerr.rdbuf(err.rdbuf());
    u.isos = get_isoforms(t, IsoformParams{}, solver, CellTypeTable{}, u.st);
    std::cerr.rdbuf(cerr_buf);
    u.warnings = err.str();
    return u;
}

}  // namespace

TEST_CASE("isoform-cap: all 21 supported isoforms are peeled") {
    const Tint t = twenty_one_isoforms();
    const CellTypeTable cts = one_type();
    const auto solver = make_solver(SolverKind::highs);

    PeelStats su;
    const std::vector<Isoform> b = get_isoforms(t, IsoformParams{}, *solver, cts, su);
    REQUIRE(b.size() == 21);
    CHECK(su.end_reads == 0);         // every read assigned
    CHECK(su.optimal == 21);          // one ILP round per isoform

    // The last isoform is the 21st middle exon with its 3 reads.
    const Isoform& last = b.back();
    REQUIRE(last.exons.size() == 3);
    CHECK(last.exons[1].iv.start == 2200);
    CHECK(last.exons[1].iv.end == 2250);
    CHECK(last.read_pos.size() == 3);
}

TEST_CASE("isoform-cap: a round without a solution takes its start, the heaviest read group, and warns") {
    const Unsolved u = peel_unsolved({5, 4, 2});
    REQUIRE(u.isos.size() == 2);
    CHECK(u.isos[0].read_pos == std::vector<uint32_t>{0, 1, 2, 3, 4});
    CHECK(u.isos[1].read_pos == std::vector<uint32_t>{5, 6, 7, 8});
    CHECK(u.isos[1].exons[1].iv.start == 300);
    CHECK(u.st.no_solution == 2);
    CHECK(u.st.optimal + u.st.feasible == 0);
    CHECK(u.st.limit_too_small == 0);
    CHECK(u.st.reads_lost == 0);
    CHECK(u.st.end_reads == 2);   // the third group is below --min-read-support: the normal end
    CHECK(u.warnings == "[freddie] warning: contig c tint 7 (11 reads): 1 ILP rounds stopped at the time limit no "
                        "better than their start and were solved again with the cap halved (0 settled by a smaller "
                        "ILP, 1 ended on one read group; 1 more ILPs; cap now 130 nonzeros); 2 ILP rounds without a "
                        "solution took their start (the heaviest read group alone as the isoform); 0 ILPs deciding "
                        "set-aside reads of capped rounds stopped no better than their start and 3 had no solution, "
                        "adding none; 0 reads left unassigned by a tint ended early\n");
}

TEST_CASE("isoform-cap: a start below --min-read-support ends the tint and its reads count as left unassigned") {
    const Unsolved u = peel_unsolved({5, 2, 2});
    REQUIRE(u.isos.size() == 1);
    CHECK(u.isos[0].read_pos.size() == 5);
    CHECK(u.st.no_solution == 2);
    CHECK(u.st.limit_too_small == 1);
    CHECK(u.st.reads_lost == 4);
    CHECK(u.st.end_reads == 0);
    CHECK(u.warnings == "[freddie] warning: contig c tint 7 (9 reads): 1 ILP rounds stopped at the time limit no "
                        "better than their start and were solved again with the cap halved (0 settled by a smaller "
                        "ILP, 1 ended on one read group; 1 more ILPs; cap now 130 nonzeros); 2 ILP rounds without a "
                        "solution took their start (the heaviest read group alone as the isoform); 0 ILPs deciding "
                        "set-aside reads of capped rounds stopped no better than their start and 3 had no solution, "
                        "adding none; 4 reads left unassigned by a tint ended early\n");
}
