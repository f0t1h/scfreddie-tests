// A round whose ILP stops at the time limit no better than its start is solved again as a
// capped round with the cap at half that ILP's nonzeros, and the tint keeps the halved cap.
// The time limit is played by a solver that returns the start for every ILP over a size.
#include <algorithm>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <doctest/doctest.h>

#include "celltypes.hpp"
#include "isoforms.hpp"
#include "solver.hpp"

using namespace freddie;

namespace {

using Exons = std::vector<std::pair<int32_t, int32_t>>;
const Exons kFull = {{0, 100}, {200, 300}, {400, 500}};
const Exons kLeft = {{200, 300}, {400, 500}};    // truncated: no first exon
const Exons kRight = {{0, 100}, {200, 300}};     // truncated: no last exon

// HiGHS for ILPs of at most `size` nonzeros; over it, the start as a feasible incumbent,
// as a solve stopped at the limit that found nothing better. Records every ILP's size.
class StallAbove final : public Solver {
public:
    explicit StallAbove(size_t size) : size_(size) {}
    std::vector<size_t> sizes;

    SolveResult solve(IlpModel model, const SolveOptions& opts) override {
        sizes.push_back(model.n_nz());
        if (model.n_nz() <= size_) return highs_->solve(std::move(model), opts);
        SolveResult r;
        r.status = SolveStatus::feasible;
        r.values.assign(model.n_cols(), 0.0);
        r.objective = model.obj_offset;
        for (size_t k = 0; k < model.start_idx.size(); ++k) {
            const auto c = static_cast<size_t>(model.start_idx[k]);
            r.values[c] = model.start_val[k];
            r.objective += model.start_val[k] * model.col_obj[c];
        }
        return r;
    }

private:
    size_t size_;
    std::unique_ptr<Solver> highs_ = make_solver(SolverKind::highs);
};

void add(Tint& t, const std::string& prefix, int n, const Exons& ex) {
    for (int i = 0; i < n; ++i) {
        Read r;
        r.name = prefix + std::to_string(i);
        for (auto [s, e] : ex) r.exons.push_back(PairedInterval{{0, 0}, {s, e}});
        t.reads.push_back(std::move(r));
    }
}

struct Outcome {
    std::vector<Isoform> isos;
    PeelStats st;
    std::vector<size_t> sizes;
};

Outcome peel(const Tint& t, size_t stall_above, size_t cap = 0) {
    IsoformParams p;
    p.max_ilp_nonzeros = cap;
    StallAbove solver(stall_above);
    Outcome o;
    o.isos = get_isoforms(t, p, solver, CellTypeTable{}, o.st);
    o.sizes = std::move(solver.sizes);
    return o;
}

std::vector<std::vector<std::string>> names(const Tint& t, const std::vector<Isoform>& isos) {
    std::vector<std::vector<std::string>> out;
    for (const Isoform& iso : isos) {
        std::vector<std::string>& v = out.emplace_back();
        for (const uint32_t p : iso.read_pos) v.push_back(t.reads[p].name);
        std::ranges::sort(v);
    }
    return out;
}

}  // namespace

TEST_CASE("stalled-rounds: a stalled round is solved again as a capped round at half its size") {
    // One isoform in three read groups: 5 full-length reads (the start), 4 shorter at the
    // left, 4 shorter at the right.
    Tint t;
    t.contig = "c";
    add(t, "f", 5, kFull);
    add(t, "l", 4, kLeft);
    add(t, "r", 4, kRight);
    const size_t first = peel(t, SIZE_MAX).sizes.front();

    const Outcome o = peel(t, first - 1);   // only the round's whole ILP stalls
    REQUIRE(o.isos.size() == 1);
    CHECK(o.isos[0].read_pos.size() == 13);
    CHECK(o.st.stalled == 1);
    CHECK(o.st.stalled_settled == 1);
    CHECK(o.st.capped == 1);
    CHECK(o.st.reads_lost == 0);
    // The same as the capped-round mechanism at that cap.
    const Outcome capped = peel(t, SIZE_MAX, first / 2);
    CHECK(names(t, o.isos) == names(t, capped.isos));
}

TEST_CASE("stalled-rounds: the halved cap carries over to the tint's later rounds") {
    // Round 1 peels 30 identical reads (one read group); the 10 reads of a second isoform,
    // which skips the middle exon, are 10 read groups and most of the ILP.
    Tint t;
    t.contig = "c";
    add(t, "a", 30, kFull);
    for (int i = 0; i < 10; ++i) add(t, "b" + std::to_string(i) + "_", 1, {{10 * i, 100}, {400, 500 - 5 * i}});
    const Outcome whole = peel(t, SIZE_MAX);
    REQUIRE(whole.sizes.size() == 2);
    REQUIRE(whole.sizes[1] > whole.sizes[0] / 2);   // round 2's whole ILP is over the halved cap

    // The cap is off, so round 2 is a capped round only through the halved cap of round 1.
    const Outcome o = peel(t, whole.sizes[0] - 1);
    CHECK(o.st.stalled == 1);
    CHECK(o.st.capped == 2);
    CHECK(names(t, o.isos) == names(t, whole.isos));
}

TEST_CASE("stalled-rounds: halving down to one read group gives the start, as without the rule") {
    // Three read groups of 5, 4 and 2 reads with different middle exons; every ILP stalls.
    // Round 1 halves down to the heaviest group; round 2 starts at the halved cap, whose
    // heaviest-groups ILP is already one group; 2 reads are left at the end.
    Tint t;
    t.contig = "c";
    add(t, "m0_", 5, {{0, 100}, {200, 250}, {2500, 2600}});
    add(t, "m1_", 4, {{0, 100}, {300, 350}, {2500, 2600}});
    add(t, "m2_", 2, {{0, 100}, {400, 450}, {2500, 2600}});
    const Outcome o = peel(t, 0);
    REQUIRE(o.isos.size() == 2);
    CHECK(o.isos[0].read_pos == std::vector<uint32_t>{0, 1, 2, 3, 4});
    CHECK(o.isos[1].read_pos == std::vector<uint32_t>{5, 6, 7, 8});
    CHECK(o.st.stalled == 1);
    CHECK(o.st.stalled_settled == 0);
    CHECK(o.st.stall_ilps >= 1);
    CHECK(o.st.capped == 2);
    CHECK(o.st.end_reads == 2);
    CHECK(o.st.reads_lost == 0);
}

TEST_CASE("stalled-rounds: a stalled round whose start is below --min-read-support no longer ends the tint") {
    // One isoform of 3 reads, each its own read group: the start has 1 read.
    Tint t;
    t.contig = "c";
    add(t, "f", 1, kFull);
    add(t, "l", 1, kLeft);
    add(t, "r", 1, kRight);
    const size_t first = peel(t, SIZE_MAX).sizes.front();

    const Outcome o = peel(t, first - 1);
    REQUIRE(o.isos.size() == 1);
    CHECK(o.isos[0].read_pos.size() == 3);
    CHECK(o.st.stalled == 1);
    CHECK(o.st.limit_too_small == 0);
    CHECK(o.st.reads_lost == 0);
}
