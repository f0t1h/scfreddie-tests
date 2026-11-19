// Unit tests for freddie::CanonMatrix (Python segment.CanonIntervals on a
// column-major N x M matrix). Every expected matrix/interval below was produced by
// the reference implementation (original-implementation/freddie/segment.py) on the
// same read sets, and the port reproduces them byte-for-byte.

#include <array>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include <doctest/doctest.h>

#include "canon_matrix.hpp"

namespace {

using namespace freddie;
using Range = std::pair<int32_t, int32_t>;
using Counts = std::pair<uint32_t, uint32_t>;

// Owning store of reads; a CanonMatrix is built straight from `store`.
struct Reads {
    std::vector<Read> store;

    void add(const std::vector<Range>& exons, const std::array<PolyA, 2>& polya = {}) {
        Read rd;
        rd.strand = '+';
        for (auto [s, e] : exons) {
            rd.exons.push_back(PairedInterval{{0, 0}, {s, e}});
        }
        rd.polya = polya;
        store.push_back(std::move(rd));
    }
};

// Right-side polyA tail of `slack` bases (length 1 tail, no overhang).
constexpr std::array<PolyA, 2> right_tail(int32_t slack) {
    return {PolyA{}, PolyA{0, 1, slack}};
}

// Per-read state strings (read i -> column j state '0'..'3', j in read order).
std::vector<std::string> rows(const CanonMatrix& cm) {
    std::vector<std::string> r;
    for (size_t i = 0; i < cm.n_reads(); ++i) {
        std::string s;
        for (size_t j = 0; j < cm.n_intervals(); ++j) {
            s += static_cast<char>('0' + static_cast<int>(cm.at(i, j)));
        }
        r.push_back(s);
    }
    return r;
}

std::vector<std::string> iv_strs(const CanonMatrix& cm) {
    std::vector<std::string> out;
    for (size_t j = 0; j < cm.n_intervals(); ++j) {
        out.push_back(std::to_string(cm.interval(j).start) + "-" +
                      std::to_string(cm.interval(j).end));
    }
    return out;
}

Counts counts(const CanonMatrix& cm, size_t j) {
    const ColumnCounts c = cm.counts(j);
    return {c.exon, c.intron};
}

// Structural invariants promised by the header after every pass, plus a recount of
// counts() from at() (catches column/interval desynchronisation).
void require_invariants(const CanonMatrix& cm) {
    for (size_t j = 0; j < cm.n_intervals(); ++j) {
        REQUIRE(cm.interval(j).start < cm.interval(j).end);  // non-empty
        if (j + 1 < cm.n_intervals()) {
            REQUIRE(cm.interval(j).end == cm.interval(j + 1).start);  // adjacent
        }
        uint32_t e = 0, in = 0;
        for (size_t i = 0; i < cm.n_reads(); ++i) {
            const Aln a = cm.at(i, j);
            const bool valid_state = a == Aln::unaln || a == Aln::intron || a == Aln::exon;
            REQUIRE(valid_state);
            if (a == Aln::exon) {
                ++e;
            } else if (a == Aln::intron) {
                ++in;
            }
        }
        REQUIRE(counts(cm, j) == Counts{e, in});
    }
}

}  // namespace

TEST_CASE("CanonMatrix construction: breakpoints and per-read states") {
    Reads r;
    r.add({{100, 300}, {500, 600}});
    r.add({{200, 300}, {500, 600}});
    const CanonMatrix cm(r.store, Overhangs::python);

    REQUIRE(cm.n_reads() == 2);
    REQUIRE(iv_strs(cm) ==
            std::vector<std::string>{"100-200", "200-300", "300-500", "500-600"});
    // read 0 exonic on [100,300), intronic on its [300,500) gap, exonic after;
    // read 1 shares the second exon but starts at 200 (unaln on [100,200)).
    REQUIRE(rows(cm) == std::vector<std::string>{"3313", "0313"});
    REQUIRE(counts(cm, 0) == Counts{1, 0});
    REQUIRE(counts(cm, 1) == Counts{2, 0});
    REQUIRE(counts(cm, 2) == Counts{0, 2});
    REQUIRE(counts(cm, 3) == Counts{2, 0});
    require_invariants(cm);
}

TEST_CASE("CanonMatrix: rows are the reads at `positions`, in that order") {
    Reads r;
    r.add({{100, 300}});           // 0: not selected
    r.add({{100, 200}, {400, 500}});  // 1
    r.add({{400, 500}});           // 2
    const CanonMatrix cm(r.store, std::vector<uint32_t>{2, 1}, Overhangs::python);

    REQUIRE(cm.n_reads() == 2);
    // Read 0 is absent, so 300 is not a breakpoint and its column does not exist.
    REQUIRE(iv_strs(cm) == std::vector<std::string>{"100-200", "200-400", "400-500"});
    REQUIRE(rows(cm) == std::vector<std::string>{"003", "313"});
    require_invariants(cm);
}

TEST_CASE("CanonMatrix: interval exactly spanning another read's splice gap") {
    // read 1 (exon inside read 0's intron) is unaln in the neighbouring columns,
    // which is where extend() (tested below) may pull it.
    Reads r;
    r.add({{100, 300}});
    r.add({{150, 200}});
    const CanonMatrix cm(r.store, Overhangs::python);
    REQUIRE(iv_strs(cm) ==
            std::vector<std::string>{"100-150", "150-200", "200-300"});
    REQUIRE(rows(cm) == std::vector<std::string>{"333", "030"});
    require_invariants(cm);
}

TEST_CASE("CanonMatrix::extend") {
    Reads r;

    SUBCASE("read ending where another read continues exonic is extended") {
        r.add({{100, 200}});  // A: ends at the column boundary
        r.add({{100, 300}});  // B: exonic across both columns, no intron starts
        CanonMatrix cm(r.store, Overhangs::python);
        cm.extend();
        REQUIRE(rows(cm) == std::vector<std::string>{"33", "33"});
        REQUIRE(counts(cm, 1) == Counts{2, 0});
        require_invariants(cm);
    }
    SUBCASE("a new exon starting on `next` blocks the extension") {
        r.add({{100, 200}});  // A: would extend past its 3' end...
        r.add({{200, 300}});  // B: ...but B starts a fresh exon exactly there
        CanonMatrix cm(r.store, Overhangs::python);
        cm.extend();
        REQUIRE(rows(cm) == std::vector<std::string>{"30", "03"});
        require_invariants(cm);
    }
    SUBCASE("a new intron starting on `next` blocks the extension") {
        r.add({{100, 200}});                       // A: candidate to extend right
        r.add({{100, 200}, {300, 400}});           // C: intron [200,300) starts at boundary
        r.add({{100, 300}});                       // D: keeps `next` exonic
        CanonMatrix cm(r.store, Overhangs::python);
        REQUIRE(iv_strs(cm) ==
                std::vector<std::string>{"100-200", "200-300", "300-400"});
        cm.extend();
        REQUIRE(rows(cm) == std::vector<std::string>{"300", "313", "330"});
        require_invariants(cm);
    }
    SUBCASE("polyA slack gates and is consumed along an extension chain") {
        // Columns right of A's exon end 200: [200,203) (3bp), [203,205) (2bp);
        // E is exonic through 205, F ends at 203 (extends freely), G starts a new
        // exon at 205. Constructed states: A=3000 E=3330 F=3300 G=0003.
        r.add({{100, 200}}, right_tail(4));
        r.add({{100, 205}});
        r.add({{100, 203}});
        r.add({{205, 210}});
        CanonMatrix cm(r.store, Overhangs::python);
        REQUIRE(iv_strs(cm) == std::vector<std::string>{"100-200", "200-203",
                                                        "203-205", "205-210"});
        REQUIRE(rows(cm) == std::vector<std::string>{"3000", "3330", "3300", "0003"});
        cm.extend();
        // slack 4: [200,203) needs 3 -> taken (slack 1 left); [203,205) needs 2 ->
        // blocked. F (no polyA) stretches to the exon E ends at 205.
        REQUIRE(rows(cm) == std::vector<std::string>{"3300", "3330", "3330", "0003"});
        require_invariants(cm);
    }
    SUBCASE("chain: slack below the first column blocks entirely") {
        r.add({{100, 200}}, right_tail(2));  // 2 < 3, the first column's length
        r.add({{100, 205}});
        r.add({{100, 203}});
        r.add({{205, 210}});
        CanonMatrix cm(r.store, Overhangs::python);
        cm.extend();
        REQUIRE(rows(cm) == std::vector<std::string>{"3000", "3330", "3330", "0003"});
    }
    SUBCASE("chain: slack covering both columns extends through the chain") {
        r.add({{100, 200}}, right_tail(6));  // 3 + 2 with 1 to spare
        r.add({{100, 205}});
        r.add({{100, 203}});
        r.add({{205, 210}});
        CanonMatrix cm(r.store, Overhangs::python);
        cm.extend();
        REQUIRE(rows(cm) == std::vector<std::string>{"3330", "3330", "3330", "0003"});
        require_invariants(cm);
    }
}

TEST_CASE("CanonMatrix::compress merges identical adjacent columns") {
    Reads r;
    // A ends at 200 inside B's exon [100,300): extend makes both columns {A,B} exon
    // and compress must rejoin them, keeping a separate unaln gap column and C's exon.
    r.add({{100, 200}});
    r.add({{100, 300}});
    r.add({{400, 500}});
    CanonMatrix cm(r.store, Overhangs::python);
    REQUIRE(iv_strs(cm) ==
            std::vector<std::string>{"100-200", "200-300", "300-400", "400-500"});
    cm.extend();
    REQUIRE(rows(cm) == std::vector<std::string>{"3300", "3300", "0003"});
    cm.compress();
    REQUIRE(iv_strs(cm) ==
            std::vector<std::string>{"100-300", "300-400", "400-500"});
    REQUIRE(rows(cm) == std::vector<std::string>{"300", "300", "003"});
    REQUIRE(counts(cm, 0) == Counts{2, 0});
    REQUIRE(counts(cm, 1) == Counts{0, 0});
    REQUIRE(counts(cm, 2) == Counts{1, 0});
    require_invariants(cm);
    cm.compress();  // idempotent
    REQUIRE(iv_strs(cm) ==
            std::vector<std::string>{"100-300", "300-400", "400-500"});
}

TEST_CASE("CanonMatrix::pop") {
    Reads r;

    SUBCASE("isolated short column is absorbed by the cheaper neighbour") {
        // cols: [0,100) exon{R0,R1}, [100,103) exon{R0}, [103,200) exon{R0,R2}.
        // cost_prev = 1 (R1), cost_next = 1 (R2); ties go to the right.
        r.add({{0, 200}});
        r.add({{0, 100}});
        r.add({{103, 200}});
        CanonMatrix cm(r.store, Overhangs::python);
        cm.pop(10);
        REQUIRE(iv_strs(cm) == std::vector<std::string>{"0-100", "100-200"});
        REQUIRE(rows(cm) == std::vector<std::string>{"33", "30", "03"});
        REQUIRE(counts(cm, 0) == Counts{2, 0});
        REQUIRE(counts(cm, 1) == Counts{2, 0});
        require_invariants(cm);
    }
    SUBCASE("when the left side is cheaper the column is absorbed left") {
        // two extra reads exonic on [103,200): cost_next = 2 > cost_prev = 1
        r.add({{0, 200}});
        r.add({{0, 100}});
        r.add({{103, 200}});
        r.add({{103, 200}});
        CanonMatrix cm(r.store, Overhangs::python);
        cm.pop(10);
        REQUIRE(iv_strs(cm) == std::vector<std::string>{"0-103", "103-200"});
        REQUIRE(rows(cm) == std::vector<std::string>{"33", "30", "03", "03"});
        REQUIRE(counts(cm, 0) == Counts{2, 0});
        REQUIRE(counts(cm, 1) == Counts{3, 0});
        require_invariants(cm);
    }
    SUBCASE("run of short columns merges by per-read majority bases") {
        // R0 exon [100,102) + intron gap [102,130) (2 exon vs 2 intron bases in the
        // run [100,102),[102,104): tie -> intron), R1 exonic across, R2 upstream,
        // R3 exon [104,130) (extended left over the merged column by the epilogue).
        r.add({{100, 102}, {130, 300}});
        r.add({{100, 300}});
        r.add({{0, 100}});
        r.add({{104, 130}});
        CanonMatrix cm(r.store, Overhangs::python);
        REQUIRE(iv_strs(cm) == std::vector<std::string>{"0-100", "100-102", "102-104",
                                                        "104-130", "130-300"});
        cm.pop(10);
        REQUIRE(iv_strs(cm) == std::vector<std::string>{"0-100", "100-130", "130-300"});
        REQUIRE(rows(cm) == std::vector<std::string>{"013", "033", "300", "030"});
        REQUIRE(counts(cm, 0) == Counts{1, 0});
        REQUIRE(counts(cm, 1) == Counts{2, 1});
        REQUIRE(counts(cm, 2) == Counts{2, 0});
        require_invariants(cm);
    }
    SUBCASE("long run of shorts collapses with exon-majority reads staying exonic") {
        // R0 exons at 0-2/3-5/6-8 (6 exon bp vs 2 intron bp over the run), R1 spans 1-7.
        r.add({{0, 2}, {3, 5}, {6, 8}});
        r.add({{1, 7}});
        CanonMatrix cm(r.store, Overhangs::python);
        cm.pop(3);
        REQUIRE(iv_strs(cm) == std::vector<std::string>{"0-8"});
        REQUIRE(rows(cm) == std::vector<std::string>{"3", "3"});
        require_invariants(cm);
    }
    SUBCASE("first column is absorbed by its only neighbour") {
        // R0's entire 3bp exon [0,3) disappears with the column; R1's states remain.
        r.add({{0, 3}});
        r.add({{0, 100}});
        CanonMatrix cm(r.store, Overhangs::python);
        cm.pop(10);
        REQUIRE(iv_strs(cm) == std::vector<std::string>{"0-100"});
        REQUIRE(rows(cm) == std::vector<std::string>{"0", "3"});
        REQUIRE(counts(cm, 0) == Counts{1, 0});
        require_invariants(cm);
    }
    SUBCASE("last column is absorbed by its only neighbour") {
        r.add({{97, 100}});
        r.add({{0, 100}});
        CanonMatrix cm(r.store, Overhangs::python);
        cm.pop(10);
        REQUIRE(iv_strs(cm) == std::vector<std::string>{"0-100"});
        REQUIRE(rows(cm) == std::vector<std::string>{"0", "3"});
        require_invariants(cm);
    }
    SUBCASE("single interval: pop is a no-op") {
        r.add({{0, 100}});
        CanonMatrix cm(r.store, Overhangs::python);
        cm.pop(10);
        REQUIRE(iv_strs(cm) == std::vector<std::string>{"0-100"});
        REQUIRE(rows(cm) == std::vector<std::string>{"3"});
        require_invariants(cm);
    }
}

TEST_CASE("CanonMatrix::canonize") {
    Reads r;

    SUBCASE("three reads with ragged boundaries canonicalize to three exons") {
        // pop(0) extends+compresses the ragged [1000,1005)/[1005,1195)/[1195,1200)
        // exons into [1000,1200) and pop(1) pulls read 0's exon end 1600 up to the
        // shared [1600,1610); every remaining boundary is a real splice of all reads.
        r.add({{1000, 1200}, {1500, 1600}});
        r.add({{1005, 1200}, {1500, 1610}});
        r.add({{1000, 1195}, {1500, 1610}});
        const CanonMatrix cm = CanonMatrix::canonize(r.store, Overhangs::python);
        REQUIRE(iv_strs(cm) ==
                std::vector<std::string>{"1000-1200", "1200-1500", "1500-1610"});
        REQUIRE(rows(cm) ==
                std::vector<std::string>{"313", "313", "313"});
        REQUIRE(counts(cm, 0) == Counts{3, 0});
        REQUIRE(counts(cm, 1) == Counts{0, 3});
        REQUIRE(counts(cm, 2) == Counts{3, 0});
        require_invariants(cm);
    }
    SUBCASE("a read nested inside another's exon is stretched to the full span") {
        r.add({{100, 300}});
        r.add({{150, 200}});
        const CanonMatrix cm = CanonMatrix::canonize(r.store, Overhangs::python);
        REQUIRE(iv_strs(cm) == std::vector<std::string>{"100-300"});
        REQUIRE(rows(cm) == std::vector<std::string>{"3", "3"});
        require_invariants(cm);
    }
    SUBCASE("single short-gap read keeps its own intron") {
        // the 50bp gap [150,200) is not short (<10 never applies); nothing to merge
        r.add({{100, 150}, {200, 250}});
        const CanonMatrix cm = CanonMatrix::canonize(r.store, Overhangs::python);
        REQUIRE(iv_strs(cm) ==
                std::vector<std::string>{"100-150", "150-200", "200-250"});
        REQUIRE(rows(cm) == std::vector<std::string>{"313"});
        require_invariants(cm);
    }
    SUBCASE("identical reads stay one exon; tails are reported per side") {
        r.add({{100, 300}}, right_tail(5));
        r.add({{100, 300}});
        const CanonMatrix cm = CanonMatrix::canonize(r.store, Overhangs::python);
        REQUIRE(iv_strs(cm) == std::vector<std::string>{"100-300"});
        REQUIRE(rows(cm) == std::vector<std::string>{"3", "3"});
        REQUIRE(cm.has_tail(0, Side::right));
        REQUIRE_FALSE(cm.has_tail(0, Side::left));
        REQUIRE_FALSE(cm.has_tail(1, Side::left));
        REQUIRE_FALSE(cm.has_tail(1, Side::right));
        require_invariants(cm);
    }
    SUBCASE("no reads yields an empty matrix") {
        const CanonMatrix cm = CanonMatrix::canonize({}, Overhangs::python);
        REQUIRE(cm.n_reads() == 0);
        REQUIRE(cm.n_intervals() == 0);
    }
}
