// No per-tint isoform cap by default: peeling stops only when the next isoform has fewer
// than --min-read-support reads. --legacy keeps Python's cap of 20.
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

TEST_CASE("isoform-cap: the default peels the 21st supported isoform the legacy cap leaves unassigned") {
    const Tint t = twenty_one_isoforms();
    const CellTypeTable cts = one_type();
    const auto solver = make_solver(SolverKind::highs);

    IsoformParams capped;
    capped.legacy = true;             // Python's cap of 20
    PeelStats sc;
    const std::vector<Isoform> a = get_isoforms(t, capped, *solver, cts, sc);
    REQUIRE(a.size() == 20);
    CHECK(sc.cap_tints == 1);
    CHECK(sc.cap_reads == 3);         // the 21st isoform's reads, left unassigned

    PeelStats su;
    const std::vector<Isoform> b = get_isoforms(t, IsoformParams{}, *solver, cts, su);
    REQUIRE(b.size() == 21);
    CHECK(su.cap_tints == 0);
    CHECK(su.cap_reads == 0);
    CHECK(su.end_reads == 0);         // every read assigned

    // The extra isoform is the 21st middle exon with its 3 reads.
    const Isoform& last = b.back();
    REQUIRE(last.exons.size() == 3);
    CHECK(last.exons[1].iv.start == 2200);
    CHECK(last.exons[1].iv.end == 2250);
    CHECK(last.read_pos.size() == 3);

    // Nothing else differs on this tint: the first 20 isoforms are those of the legacy run.
    for (size_t i = 0; i < a.size(); ++i) {
        CAPTURE(i);
        CHECK(b[i].read_pos == a[i].read_pos);
        REQUIRE(b[i].exons.size() == a[i].exons.size());
        for (size_t e = 0; e < a[i].exons.size(); ++e) {
            CHECK(b[i].exons[e].iv.start == a[i].exons[e].iv.start);
            CHECK(b[i].exons[e].iv.end == a[i].exons[e].iv.end);
        }
        CHECK(b[i].strand == a[i].strand);
        CHECK(b[i].cell_types == a[i].cell_types);
    }
    CHECK(su.optimal == sc.optimal + 1);   // one extra ILP round
}
