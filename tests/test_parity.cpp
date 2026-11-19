// Tests on a small fixture (a coordinate-sorted, indexed BAM plus its cell-type
// table). The fixture is not part of the repository: put it in the directory given
// by -DFREDDIE_TEST_DATA_DIR (default tests/data). Without it these tests are skipped.
//
// Compact vs legacy ILP formulation on fixture tints: the two models have identical
// feasible sets over the assignment columns, so they must reach the same optimum on
// every tint.
#include <cstdint>
#include <filesystem>
#include <memory>
#include <utility>
#include <vector>

#include <doctest/doctest.h>

#include "bam_reader.hpp"
#include "canon_matrix.hpp"
#include "celltypes.hpp"
#include "ilp_builder.hpp"
#include "isoforms.hpp"
#include "pipeline.hpp"
#include "read.hpp"
#include "solver.hpp"

using namespace freddie;

namespace {
bool fixture_missing() {
    return !std::filesystem::exists(FREDDIE_TEST_DATA_DIR "/fixture.bam") ||
           !std::filesystem::exists(FREDDIE_TEST_DATA_DIR "/fixture.celltypes.tsv");
}
}  // namespace

TEST_CASE("ilp: compact and legacy models agree on every fixture tint (<= 100 reads)" *
          doctest::skip(fixture_missing())) {
    BamReader bam(FREDDIE_TEST_DATA_DIR "/fixture.bam");
    const CellTypeTable cts = CellTypeTable::load(FREDDIE_TEST_DATA_DIR "/fixture.celltypes.tsv");

    PipelineParams params;
    params.bam = FREDDIE_TEST_DATA_DIR "/fixture.bam";
    params.celltypes = FREDDIE_TEST_DATA_DIR "/fixture.celltypes.tsv";
    params.mode = Mode::legacy;   // the grouping the oracle produces
    Progress progress;
    std::vector<Tint> tints;
    for_each_tint(params, bam, cts, progress, [&](Tint&& t) {
        if (t.reads.size() <= 100) tints.push_back(std::move(t));
    });
    REQUIRE(tints.size() >= 20);

    const std::unique_ptr<Solver> solver = make_solver(SolverKind::highs);
    const IlpParams ilp_params;
    std::vector<uint32_t> read_ct_set;
    size_t solved = 0;
    for (const Tint& t : tints) {
        if (t.reads.size() < 3) continue;
        read_ct_set.clear();
        for (const Read& r : t.reads) read_ct_set.push_back(r.ct_set);

        const CanonMatrix cm = CanonMatrix::canonize(t.reads, Overhangs::python);
        const IlpRows rows = IlpRows::from(cm, read_ct_set, ilp_params.cell_types);
        BuiltIlp compact = build_ilp(rows, cts, ilp_params);
        BuiltIlp legacy = build_ilp_legacy(rows, cts, ilp_params);
        CHECK(ilp_nonzeros(rows, cts, ilp_params) == compact.model.n_nz());

        const SolveResult rc = solver->solve(std::move(compact.model), SolveOptions{});
        const SolveResult rl = solver->solve(std::move(legacy.model), SolveOptions{});
        REQUIRE(rc.status == SolveStatus::optimal);
        REQUIRE(rl.status == SolveStatus::optimal);
        CHECK_MESSAGE(rc.objective == doctest::Approx(rl.objective).epsilon(1e-9), "tid ", t.tid, " reads ",
                      t.reads.size(), " compact ", rc.objective, " legacy ", rl.objective);
        ++solved;
    }
    CHECK(solved >= 10);
}

TEST_CASE("isoforms: capped rounds keep reads disjoint and isoforms supported" * doctest::skip(fixture_missing())) {
    BamReader bam(FREDDIE_TEST_DATA_DIR "/fixture.bam");
    const CellTypeTable cts = CellTypeTable::load(FREDDIE_TEST_DATA_DIR "/fixture.celltypes.tsv");
    PipelineParams params;
    params.bam = FREDDIE_TEST_DATA_DIR "/fixture.bam";
    params.celltypes = FREDDIE_TEST_DATA_DIR "/fixture.celltypes.tsv";
    Progress progress;
    std::vector<Tint> tints;
    for_each_tint(params, bam, cts, progress, [&](Tint&& t) {
        if (t.reads.size() > 50 && t.reads.size() <= 200) tints.push_back(std::move(t));
    });
    REQUIRE(!tints.empty());

    IsoformParams iso;
    iso.max_ilp_nonzeros = 2000;
    const std::unique_ptr<Solver> solver = make_solver(SolverKind::highs);
    PeelStats stats;
    for (const Tint& t : tints) {
        std::vector<uint8_t> seen(t.reads.size(), 0);
        for (const Isoform& i : get_isoforms(t, iso, Mode::current, *solver, cts, stats)) {
            CHECK(i.read_pos.size() >= static_cast<size_t>(iso.min_read_support));
            for (const uint32_t p : i.read_pos) {
                REQUIRE(p < t.reads.size());
                CHECK(seen[p] == 0);
                seen[p] = 1;
            }
        }
    }
    CHECK(stats.capped > 0);
    CHECK(stats.reads_added > 0);
}

TEST_CASE("solver: a time-limited solve returns its incumbent as Feasible" * doctest::skip(fixture_missing())) {
    // The 117-read tint of the default grouping needs over a second to prove
    // optimality; with a limit far below that the solver must still hand back the
    // incumbent, here the pipeline's start (the heaviest group alone).
    BamReader bam(FREDDIE_TEST_DATA_DIR "/fixture.bam");
    const CellTypeTable cts = CellTypeTable::load(FREDDIE_TEST_DATA_DIR "/fixture.celltypes.tsv");
    PipelineParams params;
    params.bam = FREDDIE_TEST_DATA_DIR "/fixture.bam";
    params.celltypes = FREDDIE_TEST_DATA_DIR "/fixture.celltypes.tsv";
    Progress progress;
    std::vector<Tint> tints;
    for_each_tint(params, bam, cts, progress, [&](Tint&& t) {
        if (t.reads.size() > 100 && t.reads.size() <= 200) tints.push_back(std::move(t));
    });
    REQUIRE(!tints.empty());
    const Tint& t = tints.front();

    std::vector<uint32_t> read_ct_set;
    for (const Read& r : t.reads) read_ct_set.push_back(r.ct_set);
    const CanonMatrix cm = CanonMatrix::canonize(t.reads, Overhangs::python);
    const IlpRows rows = IlpRows::from(cm, read_ct_set, CellTypes::use);
    BuiltIlp ilp = build_ilp(rows, cts, IlpParams{});
    size_t heaviest = 0;
    for (size_t g = 1; g < rows.n_groups(); ++g) {
        if (rows.weight(g) > rows.weight(heaviest)) heaviest = g;
    }
    ilp.model.start_idx = ilp.isoform_col;
    ilp.model.start_val.assign(rows.n_groups(), 0.0);
    ilp.model.start_val[heaviest] = 1.0;
    const size_t n_cols = ilp.model.n_cols();

    const std::unique_ptr<Solver> solver = make_solver(SolverKind::highs);
    const SolveResult r = solver->solve(std::move(ilp.model), SolveOptions{.time_limit_s = 0.1});
    REQUIRE(r.status == SolveStatus::feasible);
    REQUIRE(r.values.size() == n_cols);
    // Every group is assigned exactly once in the incumbent.
    for (size_t g = 0; g < rows.n_groups(); ++g) {
        const double x = r.values[static_cast<size_t>(ilp.isoform_col[g])];
        CHECK((x < 1e-6 || x > 1 - 1e-6));
    }
}
