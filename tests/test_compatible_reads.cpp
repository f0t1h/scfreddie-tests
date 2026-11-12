// Unit tests for compatible_reads.
#include <cstdint>
#include <utility>
#include <vector>

#include <doctest/doctest.h>

#include "isoforms.hpp"

using namespace freddie;

namespace {

using Range = std::pair<int32_t, int32_t>;

void add_read(Tint& t, const std::vector<Range>& exons) {
    Read rd;
    for (auto [s, e] : exons) rd.exons.push_back(PairedInterval{{0, 0}, {s, e}});
    t.reads.push_back(std::move(rd));
}

Isoform iso_of(const std::vector<Range>& exons, std::vector<uint32_t> read_pos) {
    Isoform iso;
    for (auto [s, e] : exons) iso.exons.push_back({{s, e}, 1.0});
    iso.read_pos = std::move(read_pos);
    return iso;
}

}  // namespace

TEST_CASE("compatible_reads: sub-chain reads count for every isoform that explains them") {
    Tint t;
    add_read(t, {{0, 100}, {200, 300}, {400, 500}});    // 0: full chain of A
    add_read(t, {{250, 300}, {402, 500}});              // 1: 3' piece of A, acceptor 2 bp off
    add_read(t, {{150, 300}, {400, 500}});              // 2: first exon 50 bp into A's first intron
    add_read(t, {{420, 480}});                          // 3: single exon inside the last exon
    add_read(t, {{0, 100}, {400, 500}});                // 4: skips the middle exon (B only)
    add_read(t, {{50, 100}, {200, 300}});               // 5: 5' piece of A, ILP put it elsewhere
    add_read(t, {{280, 450}});                          // 6: single exon across an intron
    const Isoform a = iso_of({{0, 100}, {200, 300}, {400, 500}}, {0, 5});
    const Isoform b = iso_of({{0, 100}, {400, 500}}, {4});
    const std::vector<Isoform> isos = {a, b};
    const auto c = compatible_reads(t, isos, 20);
    REQUIRE(c.size() == 2);
    CHECK(c[0] == std::vector<uint32_t>{0, 1, 3, 5});
    CHECK(c[1] == std::vector<uint32_t>{3, 4});
}
