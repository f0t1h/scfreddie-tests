#include <doctest/doctest.h>

#include <string_view>

#include "polya.hpp"

using freddie::PolyATail;
using freddie::find_longest_polya;

namespace {

// Default freddie scoring: A match = +1, anything else = -2, min length 10.
PolyATail f(std::string_view seq, int min_len = 10) {
    return find_longest_polya(seq, 1, -2, min_len);
}

}  // namespace

TEST_CASE("find_longest_polya handles the empty sequence") {
    CHECK(f("") == PolyATail{0, 0, 0});
    CHECK(f("", 1) == PolyATail{0, 0, 0});
}

TEST_CASE("find_longest_polya reports nothing for runs below min_len") {
    // A pure A run shorter than min_len: whole sequence reported as "before".
    CHECK(f("AAAAA") == PolyATail{5, 0, 0});
    // Exactly min_len qualifies.
    CHECK(f("AAAAAAAAAA") == PolyATail{0, 10, 0});
    // No A or T at all.
    CHECK(f("CCCCCC") == PolyATail{6, 0, 0});
}

TEST_CASE("find_longest_polya keeps one run across a single mismatch") {
    // 10 A, C, 10 A: the dip stays positive so the whole sequence is one run
    // ending at the (last) maximum, the final base.
    CHECK(f("AAAAAAAAAACAAAAAAAAAA") == PolyATail{0, 21, 0});
}

TEST_CASE("find_longest_polya takes the last index among equal maxima") {
    // Scores for 'A' over AAACAACC: 1 2 3 1 2 3 1 0. The run is [0,7); score 3
    // is reached at idx 2 and again at idx 5, so the run extent is
    // [0, 5+1) = length 6, not 3 (Python max over (score, idx) pairs).
    CHECK(f("AAACAACC", 6) == PolyATail{0, 6, 2});
    // Same sequence below the threshold: no tail reported.
    CHECK(f("AAACAACC", 10) == PolyATail{8, 0, 0});
}

TEST_CASE("find_longest_polya finds a T tail") {
    CHECK(f("CCCCCTTTTTTTTTT") == PolyATail{5, 10, 0});
}

TEST_CASE("find_longest_polya prefers A over a tied T run") {
    // 10 A then a T run of 10: the A run spans [0,14) (the C's keep it
    // positive) with argmax at the 10th A; the T run is also length 10 but is
    // tried second and only a strictly longer run would replace the result.
    CHECK(f("AAAAAAAAAACCCCTTTTTTTTTT") == PolyATail{0, 10, 14});
}

TEST_CASE("find_longest_polya reports before/after offsets") {
    // Tail not at the read end: leading bases are "before", the C's past the
    // argmax inside the same run are counted in "after".
    CHECK(f("CCAAAAAAAAAA") == PolyATail{2, 10, 0});
    CHECK(f("AAAAAAAAAACAA") == PolyATail{0, 13, 0});  // argmax re-tied at end
}
