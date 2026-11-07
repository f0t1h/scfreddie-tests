#include <cstdint>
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

// Same shape with four reads per clique, so Louvain sees two dense communities.
std::vector<Read> clique_reads() {
    std::vector<Read> reads;
    for (uint32_t i = 0; i < 4; ++i) {
        reads.push_back(gene_a_read(i));
    }
    for (uint32_t i = 4; i < 8; ++i) {
        reads.push_back(gene_b_read(i));
    }
    reads.push_back(make_read(8, {{0, 100}, {705, 800}}));
    return reads;
}

}  // namespace

TEST_CASE("BlockGraph::build blocks, edges and per-read coverage") {
    const std::vector<Read> reads = bridge_reads();
    const freddie::BlockGraph g = freddie::BlockGraph::build(reads);

    REQUIRE(g.n_blocks() == 4);
    CHECK(g.blocks[0] == (Interval{0, 100}));
    CHECK(g.blocks[1] == (Interval{200, 300}));
    CHECK(g.blocks[2] == (Interval{500, 600}));
    CHECK(g.blocks[3] == (Interval{700, 800}));

    // Edges are (a<b)-sorted and weighted by the number of distinct reads spanning them.
    REQUIRE(g.edges.size() == 3);
    CHECK(g.edges[0].a == 0);
    CHECK(g.edges[0].b == 1);
    CHECK(g.edges[0].weight == 3);
    CHECK(g.edges[1].a == 0);
    CHECK(g.edges[1].b == 3);
    CHECK(g.edges[1].weight == 1);
    CHECK(g.edges[2].a == 2);
    CHECK(g.edges[2].b == 3);
    CHECK(g.edges[2].weight == 3);

    // The bridge read covers 100 bases of block 0 and 95 of block 3.
    REQUIRE(g.cov_start[7] - g.cov_start[6] == 2);
    CHECK(g.cov_block[g.cov_start[6]] == 0);
    CHECK(g.cov_bases[g.cov_start[6]] == 100);
    CHECK(g.cov_block[g.cov_start[6] + 1] == 3);
    CHECK(g.cov_bases[g.cov_start[6] + 1] == 95);
}

TEST_CASE("partition_group: junction support decides where a bridge read lands") {
    const std::vector<Read> reads = bridge_reads();

    SUBCASE("min_junction_reads = 1 is plain single linkage: one tint") {
        freddie::TintParams p;
        p.min_junction_reads = 1;
        CHECK(groups_of(freddie::partition_group(reads, p)) ==
              std::vector<std::vector<uint32_t>>({{0, 1, 2, 3, 4, 5, 6}}));
    }
    SUBCASE("min_junction_reads = 2 cuts the bridge; it joins the side it covers most") {
        freddie::TintParams p;
        p.min_junction_reads = 2;
        CHECK(groups_of(freddie::partition_group(reads, p)) ==
              std::vector<std::vector<uint32_t>>({{0, 1, 2, 6}, {3, 4, 5}}));
    }
}

TEST_CASE("partition_group: touching exon intervals are one block, hence one tint") {
    const std::vector<Read> reads = {make_read(0, {{0, 100}}), make_read(1, {{100, 200}})};
    const freddie::BlockGraph g = freddie::BlockGraph::build(reads);
    REQUIRE(g.n_blocks() == 1);
    CHECK(g.blocks[0] == (Interval{0, 200}));
    CHECK(groups_of(freddie::partition_group(reads, freddie::TintParams{})) ==
          std::vector<std::vector<uint32_t>>({{0, 1}}));
}

TEST_CASE("partition_group: legacy keys connectivity by the stale read idx") {
    freddie::TintParams p;
    p.legacy = true;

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

TEST_CASE("partition_group: Louvain re-splits components that pass the size gate") {
    const std::vector<Read> reads = clique_reads();
    freddie::TintParams p;
    p.min_junction_reads = 1;   // keep the bridge, so one component holds all 9 reads

    SUBCASE("gate open: the two cliques separate, the bridge follows its coverage") {
        p.louvain = freddie::LouvainParams{/*gamma=*/0.25, /*min_proxy=*/1, /*min_reads=*/1};
        CHECK(groups_of(freddie::partition_group(reads, p)) ==
              std::vector<std::vector<uint32_t>>({{0, 1, 2, 3, 8}, {4, 5, 6, 7}}));
    }
    SUBCASE("gate closed by min_proxy: the component stays intact") {
        p.louvain = freddie::LouvainParams{/*gamma=*/0.25, /*min_proxy=*/10'000'000, /*min_reads=*/1};
        CHECK(groups_of(freddie::partition_group(reads, p)) ==
              std::vector<std::vector<uint32_t>>({{0, 1, 2, 3, 4, 5, 6, 7, 8}}));
    }
    SUBCASE("gate closed by min_reads: the component stays intact") {
        p.louvain = freddie::LouvainParams{/*gamma=*/0.25, /*min_proxy=*/1, /*min_reads=*/100};
        CHECK(groups_of(freddie::partition_group(reads, p)) ==
              std::vector<std::vector<uint32_t>>({{0, 1, 2, 3, 4, 5, 6, 7, 8}}));
    }
    SUBCASE("a single block has nothing to split") {
        const std::vector<Read> one_block = {make_read(0, {{0, 100}}), make_read(1, {{10, 90}}),
                                             make_read(2, {{0, 50}})};
        p.louvain = freddie::LouvainParams{/*gamma=*/0.25, /*min_proxy=*/1, /*min_reads=*/1};
        CHECK(groups_of(freddie::partition_group(one_block, p)) ==
              std::vector<std::vector<uint32_t>>({{0, 1, 2}}));
    }
}

TEST_CASE("OverlapGrouper groups envelopes and assigns read ids") {
    SUBCASE("fixed mode: unique monotonic ids across groups and contigs") {
        freddie::OverlapGrouper grouper(false);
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
        freddie::OverlapGrouper grouper(true);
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
        freddie::TintParams p;
        p.legacy = true;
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
