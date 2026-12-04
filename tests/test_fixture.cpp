// Tests on the fixture in tests/data: 207 simulated 10x alignments of chromosome 21 that make three
// tints of 54, 69 and 84 reads, and the cell lines of the reads (tests/make_fixture.sh).
#include <cstdint>
#include <memory>
#include <vector>

#include <doctest/doctest.h>

#include "bam_reader.hpp"
#include "celltypes.hpp"
#include "isoforms.hpp"
#include "pipeline.hpp"
#include "read.hpp"
#include "solver.hpp"
#include "tints.hpp"

using namespace freddie;

TEST_CASE("isoforms: capped rounds keep reads disjoint and isoforms supported") {
    BamReader bam(FREDDIE_TEST_DATA_DIR "/fixture.bam");
    const CellTypeTable cts = CellTypeTable::load(FREDDIE_TEST_DATA_DIR "/fixture.celltypes.tsv");
    PipelineParams params;
    params.bam = FREDDIE_TEST_DATA_DIR "/fixture.bam";
    params.celltypes = FREDDIE_TEST_DATA_DIR "/fixture.celltypes.tsv";
    const std::vector<Tint> tints = testutil::tints_of(params, bam, cts);
    REQUIRE(tints.size() == 3);
    CHECK(tints[0].reads.size() == 54);
    CHECK(tints[1].reads.size() == 69);
    CHECK(tints[2].reads.size() == 84);

    // Every tint's first ILP has over 5,000 nonzeros.
    IsoformParams iso;
    iso.max_ilp_nonzeros = 2000;
    const std::unique_ptr<Solver> solver = make_solver(SolverKind::highs);
    for (const Tint& t : tints) {
        PeelStats stats;
        std::vector<uint8_t> seen(t.reads.size(), 0);
        size_t assigned = 0;
        const std::vector<Isoform> isoforms = get_isoforms(t, iso, *solver, cts, stats);
        CHECK(isoforms.size() >= 2);
        for (const Isoform& i : isoforms) {
            CHECK(i.read_pos.size() >= static_cast<size_t>(iso.min_read_support));
            for (const uint32_t p : i.read_pos) {
                REQUIRE(p < t.reads.size());
                CHECK(seen[p] == 0);
                seen[p] = 1;
            }
            assigned += i.read_pos.size();
        }
        CHECK(stats.capped > 0);
        CHECK(stats.reads_added > 0);
        CHECK(stats.no_solution == 0);
        CHECK(stats.reads_lost == 0);
        CHECK(assigned + stats.end_reads + stats.exonless_reads == t.reads.size());
    }
}
