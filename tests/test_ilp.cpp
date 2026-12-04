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

TEST_CASE("ilp: a time-limited solve returns its incumbent as Feasible") {
    // Split 40 pseudo-random weights below 100 into two halves as evenly as possible under five
    // weightings at once: minimize the summed distances of the chosen weights from half the total.
    // HiGHS has an incumbent within 10 ms and has not proven optimality after 100 s.
    constexpr size_t n_rows = 5, n_binaries = 40;
    IlpModel m;
    std::vector<int32_t> x(n_binaries);
    for (int32_t& c : x) c = m.add_binary();
    std::vector<std::vector<double>> weight(n_rows, std::vector<double>(n_binaries));
    std::vector<double> half(n_rows);
    std::vector<int32_t> over(n_rows), under(n_rows);
    uint32_t state = 1;
    for (size_t i = 0; i < n_rows; ++i) {
        double sum = 0;
        for (double& w : weight[i]) {
            state = state * 1103515245u + 12345u;
            w = (state >> 16) % 100;
            sum += w;
        }
        half[i] = std::floor(sum / 2);
        over[i] = m.add_col(0.0, IlpModel::kInf, 1.0, false);
        under[i] = m.add_col(0.0, IlpModel::kInf, 1.0, false);
        IlpModel::Row row = m.row();
        for (size_t j = 0; j < n_binaries; ++j) row.put(x[j], weight[i][j]);
        row.put(over[i], -1.0).put(under[i], 1.0).eq(half[i]);
    }
    // The start chooses nothing; its objective is the sum of the halves.
    m.start_idx = x;
    m.start_val.assign(n_binaries, 0.0);
    const size_t n_cols = m.n_cols();

    const std::unique_ptr<Solver> solver = make_solver(SolverKind::highs);
    const SolveResult r = solver->solve(std::move(m), SolveOptions{.time_limit_s = 0.3});
    REQUIRE(r.status == SolveStatus::feasible);
    REQUIRE(r.values.size() == n_cols);
    double objective = 0, start_objective = 0;
    for (size_t i = 0; i < n_rows; ++i) {
        double chosen = 0;
        for (size_t j = 0; j < n_binaries; ++j) {
            const double v = r.values[static_cast<size_t>(x[j])];
            CHECK((std::abs(v) < 1e-6 || std::abs(v - 1) < 1e-6));
            chosen += weight[i][j] * v;
        }
        const double o = r.values[static_cast<size_t>(over[i])], u = r.values[static_cast<size_t>(under[i])];
        CHECK(o >= -1e-6);
        CHECK(u >= -1e-6);
        CHECK(chosen - o + u == doctest::Approx(half[i]));
        objective += o + u;
        start_objective += half[i];
    }
    CHECK(r.objective == doctest::Approx(objective));
    CHECK(r.objective <= start_objective);
}

TEST_CASE("ilp: HiGHS keeps the start on a solver that has already run for the time limit") {
    constexpr size_t n_rows = 5, n_binaries = 40;
    constexpr double limit = 0.3;
    const std::unique_ptr<Solver> solver = make_solver(SolverKind::highs);
    uint32_t state = 1;
    const auto next = [&] { state = state * 1103515245u + 12345u; return (state >> 16) % 100; };

    // First the model of the test above, which runs to the limit.
    {
        IlpModel m;
        std::vector<int32_t> x(n_binaries);
        for (int32_t& c : x) c = m.add_binary();
        for (size_t i = 0; i < n_rows; ++i) {
            std::vector<double> w(n_binaries);
            double sum = 0;
            for (double& v : w) sum += v = next();
            const int32_t over = m.add_col(0.0, IlpModel::kInf, 1.0, false);
            const int32_t under = m.add_col(0.0, IlpModel::kInf, 1.0, false);
            IlpModel::Row row = m.row();
            for (size_t j = 0; j < n_binaries; ++j) row.put(x[j], w[j]);
            row.put(over, -1.0).put(under, 1.0).eq(std::floor(sum / 2));
        }
        m.start_idx = x;
        m.start_val.assign(n_binaries, 0.0);
        REQUIRE(solver->solve(std::move(m), SolveOptions{.time_limit_s = limit}).status == SolveStatus::feasible);
    }

    // Then, on the same solver, a model whose only known solution is its start: 40 binaries
    // must hit five weighted sums exactly (the sums of a planted choice), and a continuous
    // column counts the chosen ones, so the start is partial like the pipeline's. HiGHS
    // does not find the planted choice by search within 30 s.
    IlpModel m;
    std::vector<int32_t> x(n_binaries);
    for (int32_t& c : x) c = m.add_binary();
    const int32_t count = m.add_col(0.0, IlpModel::kInf, 0.0, false);
    std::vector<double> planted(n_binaries);
    state = 7;
    for (double& p : planted) p = next() % 2;
    for (size_t i = 0; i < n_rows; ++i) {
        double target = 0;
        IlpModel::Row row = m.row();
        for (size_t j = 0; j < n_binaries; ++j) {
            const double w = next();
            row.put(x[j], w);
            target += w * planted[j];
        }
        row.eq(target);
    }
    {
        IlpModel::Row row = m.row();
        for (size_t j = 0; j < n_binaries; ++j) row.put(x[j], 1.0);
        row.put(count, -1.0).eq(0.0);
    }
    m.start_idx = x;
    m.start_val = planted;
    const SolveResult r = solver->solve(std::move(m), SolveOptions{.time_limit_s = limit});
    REQUIRE(r.has_solution());
    for (size_t j = 0; j < n_binaries; ++j) CHECK(r.values[static_cast<size_t>(x[j])] == doctest::Approx(planted[j]));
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

TEST_CASE("ilp: optimum of a synthetic tint") {
    const CellTypeTable cts = scenario_celltypes();
    const IlpParams params;   // max_correction_len 20, max_correction_count 3
    const std::unique_ptr<Solver> solver = make_solver(SolverKind::highs);

    SUBCASE("with cell types") {
        const std::vector<uint32_t> ct_set = {cts.set_of("g0"), cts.set_of("g1"), cts.set_of("g2"),
                                              cts.set_of("g3"), cts.set_of("g4")};
        const IlpRows rows = synthetic_rows(ct_set);
        BuiltIlp ilp = build_ilp(rows, cts, params);

        // Solving consumes the model; the assignment columns stay behind.
        const SolveResult rc = solver->solve(std::move(ilp.model), SolveOptions{});
        REQUIRE(rc.status == SolveStatus::optimal);
        // The isoform takes g0 and g1 (correcting g1's 15 bp intron over its two
        // columns); g2, g3 and g4 are recycled at max_correction_count + 1 each.
        // g3 cannot join: the only column it would add to the coverage is not
        // covered by any read with a cell type, which the C2IT rows forbid.
        CHECK(rc.objective == doctest::Approx(14.0));
        const std::vector<bool> bins = assignment(ilp.isoform_col, rc);
        CHECK(bins == std::vector<bool>({true, true, false, false, false}));

        // Reads come back grouped, in group order then member order.
        const Bins read_positions = read_bins(ilp, rows, rc.values);
        CHECK(read_positions.isoform == std::vector<uint32_t>({0, 7, 1}));
        CHECK(read_positions.recycle == std::vector<uint32_t>({2, 3, 4}));
    }
}
