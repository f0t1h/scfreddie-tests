// No per-tint isoform cap: peeling stops only when the next isoform has fewer than
// --min-read-support reads.
#include <cstdint>
#include <filesystem>
#include <fstream>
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
