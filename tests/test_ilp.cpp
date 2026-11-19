#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <memory>
#include <span>
#include <unistd.h>
#include <vector>

#include <doctest/doctest.h>

#include "celltypes.hpp"
#include "ilp_builder.hpp"
#include "solver.hpp"

using namespace freddie;

namespace {

// Hand-made mapped rows, i.e. what IlpRows::from produces from a canonical
// matrix: 5 groups over 6 columns (polyA, four intervals of 100/8/7/100 bp, polyA).
//   g0: exonic everywhere, 2 reads (positions 0 and 7)   -> weight 2
//   g1: intron run over the 8 + 7 bp intervals           -> correctable for 20 bp
//   g2: left polyA, intron over the 7 bp interval
//   g3: right polyA, starts one interval later
//   g4: intron in the middle, ends before the last interval
IlpRows synthetic_rows(std::span<const uint32_t> ct_set) {
    constexpr Aln u = Aln::unaln, i = Aln::intron, e = Aln::exon;
    IlpRows rows;
    rows.interval_lengths = {10, 100, 8, 7, 100, 10};
    rows.rows = {
        u, e, e, e, e, u,   //
        u, e, i, i, e, u,   //
        e, e, e, i, e, u,   //
        u, u, e, e, e, e,   //
        u, e, i, e, u, u,   //
    };
    rows.ct_set.assign(ct_set.begin(), ct_set.end());
    rows.groups.items = {0, 7, 1, 2, 3, 4};
    rows.groups.offsets = {0, 2, 3, 4, 5, 6};
    return rows;
}

// Cell-type sets for the scenario: g0 and g1 share one type, g2 carries two
// (one of them g4's), g3 has none. CellTypeTable is only loadable from a TSV.
CellTypeTable scenario_celltypes() {
    const std::filesystem::path path =
        std::filesystem::temp_directory_path() / std::format("freddie_test_celltypes_{}.tsv", ::getpid());
    {
        std::ofstream out(path);
        out << "g0\tA\ng1\tA\ng2\tB,C\ng3\t\ng4\tB\n";
    }
    return CellTypeTable::load(path);
}

// Which bin every group landed in: true = isoform, false = recycled.
std::vector<bool> assignment(std::span<const int32_t> isoform_col, const SolveResult& r) {
    std::vector<bool> out(isoform_col.size());
    for (size_t g = 0; g < out.size(); ++g) out[g] = r.values[static_cast<size_t>(isoform_col[g])] > 0.5;
    return out;
}

}  // namespace

TEST_CASE("ilp: hand-built knapsack solves to Optimal with correct values") {
    IlpModel m;
    // minimize -5 x0 - 8 x1 s.t. 3 x0 + 4 x1 <= 9, binaries
    const int32_t x0 = m.add_binary(-5.0);
    const int32_t x1 = m.add_binary(-8.0);
    m.row().put(x0, 3.0).put(x1, 4.0).le(9.0);

    const std::unique_ptr<Solver> solver = make_solver(SolverKind::highs);
    const SolveResult r = solver->solve(std::move(m), SolveOptions{});
    CHECK(r.status == SolveStatus::optimal);
    CHECK(r.values[static_cast<size_t>(x0)] == doctest::Approx(1.0));
    CHECK(r.values[static_cast<size_t>(x1)] == doctest::Approx(1.0));
    CHECK(r.objective == doctest::Approx(-13.0));
}

TEST_CASE("ilp: infeasible model reports Infeasible") {
    IlpModel m;
    const int32_t x = m.add_binary();
    const int32_t y = m.add_binary();
    m.row().put(x, 1.0).put(y, 1.0).ge(3.0);   // impossible for two binaries

    const std::unique_ptr<Solver> solver = make_solver(SolverKind::highs);
    const SolveResult r = solver->solve(std::move(m), SolveOptions{});
    CHECK(r.status == SolveStatus::infeasible);
}

TEST_CASE("ilp: HiGHS throws on an option it rejects and on a malformed model") {
    const std::unique_ptr<Solver> solver = make_solver(SolverKind::highs);
    IlpModel ok;
    ok.row().put(ok.add_binary(), 1.0).le(1.0);
    SolveOptions bad_threads;
    bad_threads.threads = -1;
    CHECK_THROWS_WITH_AS(solver->solve(std::move(ok), bad_threads), "HiGHS: cannot set option threads",
                         std::runtime_error);

    IlpModel bad;
    (void)bad.add_binary();
    bad.row().put(5, 1.0).le(1.0);   // column 5 does not exist
    CHECK_THROWS_WITH_AS(solver->solve(std::move(bad), SolveOptions{}), "HiGHS rejected the model", std::runtime_error);
}

TEST_CASE("ilp: compact and legacy builders reach the same optimum") {
    const CellTypeTable cts = scenario_celltypes();
    const IlpParams params;   // max_correction_len 20, max_correction_count 3
    const std::unique_ptr<Solver> solver = make_solver(SolverKind::highs);

    SUBCASE("with cell types") {
        const std::vector<uint32_t> ct_set = {cts.set_of("g0"), cts.set_of("g1"), cts.set_of("g2"),
                                              cts.set_of("g3"), cts.set_of("g4")};
        const IlpRows rows = synthetic_rows(ct_set);
        BuiltIlp compact = build_ilp(rows, cts, params);
        BuiltIlp legacy = build_ilp_legacy(rows, cts, params);

        // Solving consumes the model; the assignment columns stay behind.
        const SolveResult rc = solver->solve(std::move(compact.model), SolveOptions{});
        const SolveResult rl = solver->solve(std::move(legacy.model), SolveOptions{});
        REQUIRE(rc.status == SolveStatus::optimal);
        REQUIRE(rl.status == SolveStatus::optimal);
        // The isoform takes g0 and g1 (correcting g1's 15 bp intron over its two
        // columns); g2, g3 and g4 are recycled at max_correction_count + 1 each.
        // g3 cannot join: the only column it would add to the coverage is not
        // covered by any read with a cell type, which the C2IT rows forbid.
        CHECK(rc.objective == doctest::Approx(14.0));
        CHECK(rl.objective == doctest::Approx(rc.objective));
        const std::vector<bool> bins = assignment(compact.isoform_col, rc);
        CHECK(bins == std::vector<bool>({true, true, false, false, false}));
        CHECK(assignment(legacy.isoform_col, rl) == bins);

        // Reads come back grouped, in group order then member order.
        const Bins read_positions = read_bins(compact, rows, rc.values);
        CHECK(read_positions.isoform == std::vector<uint32_t>({0, 7, 1}));
        CHECK(read_positions.recycle == std::vector<uint32_t>({2, 3, 4}));
    }

    SUBCASE("ignoring cell types") {
        // Every group loses its type, so the legacy model falls back to Python's
        // single dummy type while the compact one drops the machinery entirely.
        IlpParams ignore = params;
        ignore.cell_types = CellTypes::ignore;
        const std::vector<uint32_t> ct_set(5, 0);
        const IlpRows rows = synthetic_rows(ct_set);
        BuiltIlp compact = build_ilp(rows, cts, ignore);
        BuiltIlp legacy = build_ilp_legacy(rows, cts, ignore);
        const SolveResult rc = solver->solve(std::move(compact.model), SolveOptions{});
        const SolveResult rl = solver->solve(std::move(legacy.model), SolveOptions{});
        REQUIRE(rc.status == SolveStatus::optimal);
        REQUIRE(rl.status == SolveStatus::optimal);
        CHECK(rl.objective == doctest::Approx(rc.objective));
        // Without the cell-type rows g3 joins the isoform, which is cheaper.
        CHECK(rc.objective < 14.0);
        CHECK(assignment(compact.isoform_col, rc) == assignment(legacy.isoform_col, rl));
    }
}
