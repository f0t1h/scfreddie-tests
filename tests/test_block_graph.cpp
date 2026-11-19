#include <algorithm>
#include <cstdint>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include <doctest/doctest.h>

#include "block_graph.hpp"
#include "overlap_groups.hpp"
#include "partition.hpp"
#include "tint_partition.hpp"

namespace {

using freddie::Interval;
using freddie::PairedInterval;
using freddie::Partition;
using freddie::Read;

Read make_read(uint32_t idx, std::vector<std::pair<int32_t, int32_t>> exons) {
    Read r;
    r.idx = idx;
    r.name = "r" + std::to_string(idx);
    for (auto [s, e] : exons) {
        r.exons.push_back(PairedInterval{Interval{s, e}, Interval{s, e}});
    }
    return r;
}

// Gene-A-style read: two exons [0,100)+[200,300).
Read gene_a_read(uint32_t idx) { return make_read(idx, {{0, 100}, {200, 300}}); }

// Gene-B-style read: two exons [500,600)+[700,800).
Read gene_b_read(uint32_t idx) { return make_read(idx, {{500, 600}, {700, 800}}); }

std::vector<std::vector<uint32_t>> groups_of(const Partition& p) {
    std::vector<std::vector<uint32_t>> out;
    for (size_t g = 0; g < p.size(); ++g) {
        out.emplace_back(p[g].begin(), p[g].end());
    }
    return out;
}

// Gene A (reads 0..2) and gene B (reads 3..5) plus one bridge read joining them
// with 100 exonic bases on the A side and 95 on the B side (no coverage tie).
std::vector<Read> bridge_reads() {
    std::vector<Read> reads;
    for (uint32_t i = 0; i < 3; ++i) {
        reads.push_back(gene_a_read(i));
    }
    for (uint32_t i = 3; i < 6; ++i) {
        reads.push_back(gene_b_read(i));
    }
    reads.push_back(make_read(6, {{0, 100}, {705, 800}}));
    return reads;
}

// Tints by definition, without blocks: exons that overlap or touch belong together, and
// so do the exons of one read. Groups ordered by their leftmost exon, reads ascending.
std::vector<std::vector<uint32_t>> tints_by_definition(const std::vector<Read>& reads) {
    struct Exon {
        int32_t s, e;
        uint32_t read;
    };
    std::vector<Exon> exons;
    for (uint32_t r = 0; r < reads.size(); ++r) {
        for (const PairedInterval& pe : reads[r].exons) {
            exons.push_back({pe.target.start, pe.target.end, r});
        }
    }
    std::vector<uint32_t> parent(exons.size());
    std::iota(parent.begin(), parent.end(), 0u);
    const auto find = [&](uint32_t x) {
        while (parent[x] != x) {
            x = parent[x];
        }
        return x;
    };
    for (uint32_t i = 0; i < exons.size(); ++i) {
        for (uint32_t j = i + 1; j < exons.size(); ++j) {
            if (exons[i].read == exons[j].read || (exons[i].s <= exons[j].e && exons[j].s <= exons[i].e)) {
                parent[find(i)] = find(j);
            }
        }
    }
    std::map<uint32_t, std::pair<int32_t, std::vector<uint32_t>>> comps;   // root -> leftmost start, reads
    for (uint32_t i = 0; i < exons.size(); ++i) {
        auto [it, fresh] = comps.try_emplace(find(i), exons[i].s, std::vector<uint32_t>{});
        it->second.first = std::min(it->second.first, exons[i].s);
        it->second.second.push_back(exons[i].read);
    }
    std::vector<std::pair<int32_t, std::vector<uint32_t>>> ordered;
    for (auto& [root, comp] : comps) {
        std::sort(comp.second.begin(), comp.second.end());
        comp.second.erase(std::unique(comp.second.begin(), comp.second.end()), comp.second.end());
        ordered.push_back(std::move(comp));
    }
    std::sort(ordered.begin(), ordered.end());
    std::vector<std::vector<uint32_t>> out;
    for (auto& [start, members] : ordered) {
        out.push_back(std::move(members));
    }
    return out;
}

}  // namespace

TEST_CASE("BlockGraph::build blocks and per-read coverage") {
    const std::vector<Read> reads = bridge_reads();
    const freddie::BlockGraph g = freddie::BlockGraph::build(reads);

    REQUIRE(g.n_blocks() == 4);
    CHECK(g.blocks[0] == (Interval{0, 100}));
    CHECK(g.blocks[1] == (Interval{200, 300}));
    CHECK(g.blocks[2] == (Interval{500, 600}));
    CHECK(g.blocks[3] == (Interval{700, 800}));

    // A gene-A read covers blocks 0 and 1; the bridge read covers blocks 0 and 3.
    REQUIRE(g.n_reads() == 7);
    REQUIRE(g.cov_start[1] - g.cov_start[0] == 2);
    CHECK(g.cov_block[g.cov_start[0]] == 0);
    CHECK(g.cov_block[g.cov_start[0] + 1] == 1);
    REQUIRE(g.cov_start[7] - g.cov_start[6] == 2);
    CHECK(g.cov_block[g.cov_start[6]] == 0);
    CHECK(g.cov_block[g.cov_start[6] + 1] == 3);
}

TEST_CASE("BlockGraph::build lists a block once for a read with several exons in it") {
    const std::vector<Read> reads = {make_read(0, {{0, 100}}), make_read(1, {{0, 40}, {60, 100}, {200, 300}})};
    const freddie::BlockGraph g = freddie::BlockGraph::build(reads);
    REQUIRE(g.n_blocks() == 2);
    REQUIRE(g.cov_start[2] - g.cov_start[1] == 2);
    CHECK(g.cov_block[g.cov_start[1]] == 0);
    CHECK(g.cov_block[g.cov_start[1] + 1] == 1);
}

TEST_CASE("partition_group: a read links every block it covers") {
    const std::vector<Read> reads = {make_read(0, {{0, 100}}), make_read(1, {{200, 300}}), make_read(2, {{400, 500}}),
                                     make_read(3, {{0, 100}, {200, 300}, {400, 500}})};
    CHECK(groups_of(freddie::partition_group(reads, freddie::Mode::current)) ==
          std::vector<std::vector<uint32_t>>({{0, 1, 2, 3}}));
}

TEST_CASE("partition_group: links chain through reads that share a block") {
    const std::vector<Read> reads = {make_read(0, {{0, 100}, {200, 300}}), make_read(1, {{200, 300}, {400, 500}}),
                                     make_read(2, {{400, 500}, {600, 700}}), make_read(3, {{900, 1000}})};
    CHECK(groups_of(freddie::partition_group(reads, freddie::Mode::current)) ==
          std::vector<std::vector<uint32_t>>({{0, 1, 2}, {3}}));
}

TEST_CASE("partition_group: a block lying between two linked blocks stays apart unless a read covers it") {
    const std::vector<Read> reads = {make_read(0, {{0, 100}, {400, 500}}), make_read(1, {{200, 300}}),
                                     make_read(2, {{400, 500}})};
    CHECK(groups_of(freddie::partition_group(reads, freddie::Mode::current)) ==
          std::vector<std::vector<uint32_t>>({{0, 2}, {1}}));
}

TEST_CASE("partition_group: tints equal the components of overlapping exons and shared reads on random read sets") {
    std::mt19937 rng(1);
    const auto below = [&](uint32_t n) { return static_cast<int32_t>(rng() % n); };
    int several_tints = 0;
    int long_reads = 0;
    for (int trial = 0; trial < 500; ++trial) {
        std::vector<Read> reads;
        const int n_reads = 1 + below(10);
        for (int r = 0; r < n_reads; ++r) {
            std::vector<std::pair<int32_t, int32_t>> exons;
            int32_t pos = below(150);
            const int n_exons = 1 + below(5);
            for (int x = 0; x < n_exons; ++x) {
                const int32_t len = 1 + below(8);
                exons.emplace_back(pos, pos + len);
                pos += len + 1 + below(20);
            }
            if (n_exons >= 3) {
                ++long_reads;
            }
            reads.push_back(make_read(static_cast<uint32_t>(r), std::move(exons)));
        }
        const std::vector<std::vector<uint32_t>> expected = tints_by_definition(reads);
        if (expected.size() > 1) {
            ++several_tints;
        }
        CHECK(groups_of(freddie::partition_group(reads, freddie::Mode::current)) == expected);
    }
    CHECK(several_tints > 50);
    CHECK(long_reads > 50);
}

TEST_CASE("partition_group: one bridge read links two genes into one tint (single linkage, as Python)") {
    const std::vector<Read> reads = bridge_reads();
    CHECK(groups_of(freddie::partition_group(reads, freddie::Mode::current)) ==
          std::vector<std::vector<uint32_t>>({{0, 1, 2, 3, 4, 5, 6}}));
}

TEST_CASE("partition_group: touching exon intervals are one block, hence one tint") {
    const std::vector<Read> reads = {make_read(0, {{0, 100}}), make_read(1, {{100, 200}})};
    const freddie::BlockGraph g = freddie::BlockGraph::build(reads);
    REQUIRE(g.n_blocks() == 1);
    CHECK(g.blocks[0] == (Interval{0, 200}));
    CHECK(groups_of(freddie::partition_group(reads, freddie::Mode::current)) ==
          std::vector<std::vector<uint32_t>>({{0, 1}}));
}

TEST_CASE("partition_group: legacy keys connectivity by the stale read idx") {
    const freddie::Mode p = freddie::Mode::legacy;

    SUBCASE("colliding idx merges disjoint exons into one tint") {
        const std::vector<Read> reads = {make_read(7, {{0, 100}}), make_read(7, {{500, 600}})};
        CHECK(groups_of(freddie::partition_group(reads, p)) ==
              std::vector<std::vector<uint32_t>>({{0, 1}}));
    }
    SUBCASE("distinct idxs stay separate, in genomic order") {
        const std::vector<Read> reads = {make_read(8, {{500, 600}}), make_read(7, {{0, 100}})};
        CHECK(groups_of(freddie::partition_group(reads, p)) ==
              std::vector<std::vector<uint32_t>>({{1}, {0}}));
    }
    SUBCASE("a read bridging two blocks keeps them together") {
        const std::vector<Read> reads = {make_read(0, {{0, 100}}), make_read(1, {{500, 600}}),
                                         make_read(2, {{0, 100}, {500, 600}})};
        CHECK(groups_of(freddie::partition_group(reads, p)) ==
              std::vector<std::vector<uint32_t>>({{0, 1, 2}}));
    }
}

TEST_CASE("OverlapGrouper groups envelopes and assigns read ids") {
    SUBCASE("fixed mode: unique monotonic ids across groups and contigs") {
        freddie::OverlapGrouper grouper(freddie::Mode::current);
        CHECK(!grouper.push(make_read(0, {{0, 100}})).has_value());
        CHECK(!grouper.push(make_read(1, {{50, 150}})).has_value());
        auto g = grouper.push(make_read(2, {{400, 500}}));   // gap: yields the first two
        REQUIRE(g.has_value());
        REQUIRE(g->size() == 2);
        CHECK((*g)[0].idx == 0);
        CHECK((*g)[1].idx == 1);
        auto rest = grouper.flush();
        REQUIRE(rest.has_value());
        REQUIRE(rest->size() == 1);
        CHECK((*rest)[0].idx == 2);
        // A new contig keeps counting.
        CHECK(!grouper.push(make_read(3, {{0, 50}})).has_value());
        auto last = grouper.flush();
        REQUIRE(last.has_value());
        CHECK((*last)[0].idx == 3);
    }
    SUBCASE("legacy mode: idx = group size + per-contig base, collisions included") {
        // Group 1 is one read [0,100). Group 2 opens with B [200,205)+[300,305),
        // whose idx is the OLD group size (1) + base (0), and continues with C
        // [206,210), whose idx is group size (1) + base (0): the same value.
        freddie::OverlapGrouper grouper(freddie::Mode::legacy);
        CHECK(!grouper.push(make_read(0, {{0, 100}})).has_value());
        auto first = grouper.push(make_read(1, {{200, 205}, {300, 305}}));
        REQUIRE(first.has_value());
        REQUIRE(first->size() == 1);
        CHECK((*first)[0].idx == 0);
        CHECK(!grouper.push(make_read(2, {{206, 210}})).has_value());
        auto second = grouper.flush();
        REQUIRE(second.has_value());
        REQUIRE(second->size() == 2);
        CHECK((*second)[0].idx == 1);
        CHECK((*second)[1].idx == 1);
        // The colliding pair becomes one legacy tint although B (blocks 0 and 2)
        // and C (block 1) never share an exon.
        const freddie::Mode p = freddie::Mode::legacy;
        CHECK(groups_of(freddie::partition_group(*second, p)) ==
              std::vector<std::vector<uint32_t>>({{0, 1}}));
        // The next contig's base advanced by the whole previous contig (3 reads).
        CHECK(!grouper.push(make_read(3, {{0, 50}})).has_value());
        auto third = grouper.flush();
        REQUIRE(third.has_value());
        REQUIRE(third->size() == 1);
        CHECK((*third)[0].idx == 3);
    }
}

TEST_CASE("Partition::from_labels groups by label, ascending, dropping empty labels") {
    const std::vector<uint32_t> labels = {2, 0, 2, 1, 0};
    const Partition p = Partition::from_labels(labels, 4);   // label 3 is unused
    CHECK(groups_of(p) == std::vector<std::vector<uint32_t>>({{1, 4}, {3}, {0, 2}}));

    CHECK(Partition::from_labels({}, 3).size() == 0);
    CHECK(Partition::from_labels(labels, 0).size() == 0);
}
