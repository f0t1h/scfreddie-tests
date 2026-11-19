// Truncation coverage (default): in the ILP's cell-line coverage rows, a read with a polyA tail
// on one end only also counts on the columns beyond its other end. `off` is the internal
// model without the rule, kept for these before/after checks.
#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include <unistd.h>

#include <doctest/doctest.h>

#include "canon_matrix.hpp"
#include "celltypes.hpp"
#include "ilp_builder.hpp"
#include "isoforms.hpp"
#include "solver.hpp"

using namespace freddie;

namespace {

using Exons = std::vector<std::pair<int32_t, int32_t>>;
using Names = std::vector<std::string_view>;

// + strand read; `tail`: polyA tail on its 3' (right) end.
Read mk(const std::string& name, const Exons& ex, uint32_t ct, bool tail = true) {
    Read r;
    r.name = name;
    r.ct_set = ct;
    if (tail) r.polya[1] = PolyA{0, 20, 0};
    for (auto [s, e] : ex) r.exons.push_back(PairedInterval{{0, 0}, {s, e}});
    return r;
}

CellTypeTable four_types() {
    const auto tsv = std::filesystem::temp_directory_path() / ("trcov_ct_" + std::to_string(::getpid()) + ".tsv");
    { std::ofstream o(tsv); o << "ra\tta\nrb\ttb\nrc\ttc\nrd\ttd\n"; }
    CellTypeTable cts = CellTypeTable::load(tsv);
    std::filesystem::remove(tsv);
    return cts;
}

const Exons kFull{{100, 200}, {300, 400}, {500, 600}};
const Exons kTrunc{{330, 400}, {500, 600}};   // 5' end lost inside exon 2

void add(Tint& t, const std::string& name, int n, const Exons& ex, uint32_t ct, bool tail = true) {
    for (int i = 0; i < n; ++i) t.reads.push_back(mk(name + std::to_string(i), ex, ct, tail));
}

// Reads 0-3 full length (ta); 4-8 truncated (tb), no full-length read of tb; 9-11 an
// alternative first exon 50 bp into the first intron (tc). The tb reads fit the tc
// isoform too; ta outweighs tc so that the full-length isoform is the unique optimum.
Tint case_truncated(const CellTypeTable& cts) {
    Tint t;
    t.contig = "c";
    add(t, "full", 4, kFull, cts.set_of("ra"));
    add(t, "trunc", 5, kTrunc, cts.set_of("rb"));
    add(t, "alt", 3, {{250, 400}, {500, 600}}, cts.set_of("rc"));
    return t;
}

// Reads 0-2 full length (ta); 3-7 truncated with an earlier tail at 560 (tb); 8-10
// truncated with the full-length tail (td).
Tint case_earlier_tail(const CellTypeTable& cts) {
    Tint t;
    t.contig = "c";
    add(t, "full", 3, kFull, cts.set_of("ra"));
    add(t, "early", 5, {{330, 400}, {500, 560}}, cts.set_of("rb"));
    add(t, "trunc", 3, kTrunc, cts.set_of("rd"));
    return t;
}

// Reads 0-2 full length (ta); 3-7 truncated without a tail (tb); 8-10 truncated with a
// tail (td).
Tint case_untailed(const CellTypeTable& cts) {
    Tint t;
    t.contig = "c";
    add(t, "full", 3, kFull, cts.set_of("ra"));
    add(t, "notail", 5, kTrunc, cts.set_of("rb"), false);
    add(t, "trunc", 3, kTrunc, cts.set_of("rd"));
    return t;
}

IsoformParams params(TruncationCoverage mode) {
    IsoformParams p;
    p.ilp.truncation_coverage = mode;
    return p;
}

// The form the pipeline uses.
constexpr TruncationCoverage kOption = TruncationCoverage::chained;

std::vector<Isoform> run(const Tint& t, const CellTypeTable& cts, const IsoformParams& p) {
    const auto solver = make_solver(SolverKind::highs);
    PeelStats st;
    std::vector<Isoform> isos = get_isoforms(t, p, Mode::current, *solver, cts, st);
    for (auto& iso : isos) std::ranges::sort(iso.read_pos);
    return isos;
}

const Isoform& of_read(const std::vector<Isoform>& isos, uint32_t read) {
    for (const auto& iso : isos)
        if (std::ranges::binary_search(iso.read_pos, read)) return iso;
    FAIL("read " << read << " is in no isoform");
    return isos.front();
}

Exons exons(const Isoform& iso) {
    Exons out;
    for (const auto& e : iso.exons) out.emplace_back(e.iv.start, e.iv.end);
    return out;
}

std::vector<uint32_t> range(uint32_t a, uint32_t b) {
    std::vector<uint32_t> out;
    for (uint32_t i = a; i < b; ++i) out.push_back(i);
    return out;
}

}  // namespace

TEST_CASE("truncation-coverage: a cell line with only truncated reads joins the full-length isoform") {
    const CellTypeTable cts = four_types();
    const Tint t = case_truncated(cts);
    const auto before = run(t, cts, params(TruncationCoverage::off));
    const auto after = run(t, cts, params(kOption));
    REQUIRE(before.size() == 3);   // full (ta), fragment (tb), alternative first exon (tc)
    CHECK(of_read(before, 4).read_pos == range(4, 9));

    REQUIRE(after.size() == 2);
    const Isoform& full = of_read(after, 0);
    CHECK(full.read_pos == range(0, 9));
    CHECK(full.cell_types == Names{"NA", "ta", "tb"});
    CHECK(exons(full) == exons(of_read(before, 0)));
    CHECK(exons(full) == kFull);

    const Isoform& alt = of_read(after, 9);
    CHECK(&alt != &full);
    CHECK(alt.read_pos == of_read(before, 9).read_pos);
    CHECK(exons(alt) == exons(of_read(before, 9)));
    CHECK(alt.cell_types == of_read(before, 9).cell_types);
}

TEST_CASE("truncation-coverage: a read ending at an earlier tail stays strict") {
    const CellTypeTable cts = four_types();
    const Tint t = case_earlier_tail(cts);
    const auto before = run(t, cts, params(TruncationCoverage::off));
    const auto after = run(t, cts, params(kOption));
    REQUIRE(before.size() == 3);

    REQUIRE(after.size() == 2);
    const Isoform& full = of_read(after, 0);
    CHECK(full.read_pos == std::vector<uint32_t>{0, 1, 2, 8, 9, 10});   // td joins
    CHECK(full.cell_types == Names{"NA", "ta", "td"});
    CHECK(exons(full) == kFull);
    const Isoform& early = of_read(after, 3);   // tb stays apart, as before
    CHECK(&early != &full);
    CHECK(early.read_pos == of_read(before, 3).read_pos);
    CHECK(exons(early) == exons(of_read(before, 3)));
}

TEST_CASE("truncation-coverage: a read without a tail stays strict") {
    const CellTypeTable cts = four_types();
    const Tint t = case_untailed(cts);
    const auto before = run(t, cts, params(TruncationCoverage::off));
    const auto after = run(t, cts, params(kOption));
    REQUIRE(before.size() == 3);

    REQUIRE(after.size() == 2);
    const Isoform& full = of_read(after, 0);
    CHECK(full.read_pos == std::vector<uint32_t>{0, 1, 2, 8, 9, 10});   // td joins
    CHECK(full.cell_types == Names{"NA", "ta", "td"});
    const Isoform& notail = of_read(after, 3);   // tb stays apart, as before
    CHECK(&notail != &full);
    CHECK(notail.read_pos == of_read(before, 3).read_pos);
    CHECK(exons(notail) == exons(of_read(before, 3)));
}

TEST_CASE("truncation-coverage: chained and direct forms give the same assignments") {
    const CellTypeTable cts = four_types();
    for (const Tint& t : {case_truncated(cts), case_earlier_tail(cts), case_untailed(cts)}) {
        // Every round, through get_isoforms.
        const auto chained = run(t, cts, params(kOption));
        const auto direct = run(t, cts, params(TruncationCoverage::direct));
        REQUIRE(chained.size() == direct.size());
        CHECK(chained.size() == 2);
        for (size_t i = 0; i < chained.size(); ++i) {
            CHECK(chained[i].read_pos == direct[i].read_pos);
            CHECK(exons(chained[i]) == exons(direct[i]));
        }

        // The first round's model: same optimum and bins; ilp_nonzeros matches each model.
        std::vector<uint32_t> ct_set;
        for (const Read& r : t.reads) ct_set.push_back(r.ct_set);
        const IlpRows rows = IlpRows::from(CanonMatrix::canonize(t.reads, Overhangs::python), ct_set, CellTypes::use);
        const auto solver = make_solver(SolverKind::highs);
        std::vector<Bins> bins;
        std::vector<double> objective;
        for (const TruncationCoverage mode : {kOption, TruncationCoverage::direct}) {
            IlpParams p;
            p.truncation_coverage = mode;
            BuiltIlp ilp = build_ilp(rows, cts, p);
            CHECK(ilp_nonzeros(rows, cts, p) == ilp.model.n_nz());
            const SolveResult res = solver->solve(std::move(ilp.model), SolveOptions{});
            REQUIRE(res.status == SolveStatus::optimal);
            objective.push_back(res.objective);
            bins.push_back(read_bins(ilp, rows, res.values));
        }
        CHECK(objective[0] == doctest::Approx(objective[1]));
        std::ranges::sort(bins[0].isoform);
        std::ranges::sort(bins[1].isoform);
        CHECK(bins[0].isoform == bins[1].isoform);
    }
}
