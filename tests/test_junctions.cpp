// `freddie-core junctions`: the BED12 junction list of the second alignment pass (primary alignments with
// MAPQ >= 1 of one or more BAMs, pooled, every N operation, transcript strand by majority over all of them,
// junctions without a majority not written; genome order).
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <sys/wait.h>

#include <doctest/doctest.h>

#include "bam_reader.hpp"
#include "junctions.hpp"
#include "sam_bam.hpp"

using namespace freddie;

namespace {

// Query length of a CIGAR: its M, I, S, = and X operations.
int query_length(const std::string& cigar) {
    int total = 0, n = 0;
    for (const char c : cigar) {
        if (c >= '0' && c <= '9') {
            n = n * 10 + (c - '0');
            continue;
        }
        if (c == 'M' || c == 'I' || c == 'S' || c == '=' || c == 'X') total += n;
        n = 0;
    }
    return total;
}

std::string sam_line(const std::string& name, int flag, const std::string& contig, int pos, int mapq,
                     const std::string& cigar, const std::string& tags = "") {
    return name + "\t" + std::to_string(flag) + "\t" + contig + "\t" + std::to_string(pos) + "\t" +
           std::to_string(mapq) + "\t" + cigar + "\t*\t0\t0\t" + std::string(query_length(cigar), 'C') + "\t*" +
           (tags.empty() ? "" : "\t" + tags) + "\n";
}

// chrB comes first in the header, so first in the BED.
const char* kSamHeader = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrB\tLN:5000000\n@SQ\tSN:chrA\tLN:5000000\n";

std::string reads() {
    std::string sam = kSamHeader;
    // chrB
    sam += sam_line("tie_plus", 0, "chrB", 1001, 60, "100M200N100M", "ts:A:+");           // +
    sam += sam_line("tie_minus", 16, "chrB", 1001, 60, "100M200N100M", "ts:A:+");         // reverse: -; tie: not written
    sam += sam_line("deletion", 0, "chrB", 5001, 60, "50M20D50M", "ts:A:-");              // D is not an intron
    sam += sam_line("rev_rev", 16, "chrB", 9001, 60, "20M10D20M100N20M2I20M", "ts:A:-");  // reverse of -: +
    // chrA
    sam += sam_line("minus1", 0, "chrA", 2001, 60, "30M500N30M300N30M", "ts:A:-");
    sam += sam_line("minus2", 16, "chrA", 2001, 60, "30M500N30M", "ts:A:+");
    sam += sam_line("plus1", 0, "chrA", 2001, 60, "30M500N30M", "ts:A:+");
    sam += sam_line("shorter", 0, "chrA", 2001, 60, "30M400N30M", "ts:A:+");
    sam += sam_line("no_ts", 16, "chrA", 3001, 60, "10S40M100N40M5H");                    // no vote: not written
    sam += sam_line("no_ts2", 0, "chrA", 3501, 60, "40M100N40M");                          // no vote
    sam += sam_line("minus3", 16, "chrA", 3501, 60, "40M100N40M", "ts:A:+");              // -
    sam += sam_line("mapq0", 0, "chrA", 4001, 0, "40M100N40M", "ts:A:-");
    sam += sam_line("secondary", 256, "chrA", 4001, 60, "40M77N40M", "ts:A:-");
    sam += sam_line("supplementary", 2048, "chrA", 4001, 60, "40M88N40M", "ts:A:-");
    sam += sam_line("unmapped", 4, "chrA", 4001, 60, "40M99N40M", "ts:A:-");
    return sam;
}

std::string bed_line(const std::string& contig, int start, int end, int i, char strand) {
    const std::string a = std::to_string(start - 1), b = std::to_string(end + 1);
    return contig + "\t" + a + "\t" + b + "\tj" + std::to_string(i) + "\t0\t" + strand + "\t" + a + "\t" + b +
           "\t0\t2\t1,1,\t0," + std::to_string(end - start + 1) + ",\n";
}

// Introns 0-based, half-open; contigs in header order (chrB, then chrA).
const std::string kExpected = bed_line("chrB", 9050, 9150, 0, '+') + bed_line("chrA", 2030, 2430, 1, '+') +
                              bed_line("chrA", 2030, 2530, 2, '-') + bed_line("chrA", 2560, 2860, 3, '-') +
                              bed_line("chrA", 3540, 3640, 4, '-');

std::string slurp(const std::filesystem::path& p) {
    std::ifstream in(p);
    std::stringstream s;
    s << in.rdbuf();
    return s.str();
}

int freddie_core(const std::string& args) {
    const std::string cmd = std::string(FREDDIE_CORE_BIN) + " " + args;
    const int status = std::system(cmd.c_str());
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

// A second pass over the same reference (e.g. another minimap2 preset), pooled with reads().
std::string other_reads() {
    std::string sam = kSamHeader;
    sam += sam_line("breaks_tie", 0, "chrB", 1001, 60, "100M200N100M", "ts:A:+");   // tie in reads() becomes +
    sam += sam_line("flip1", 0, "chrA", 2001, 60, "30M400N30M", "ts:A:-");          // + in reads(), - pooled
    sam += sam_line("flip2", 16, "chrA", 2001, 60, "30M400N30M", "ts:A:+");
    sam += sam_line("only_here", 0, "chrA", 7001, 60, "50M100N50M", "ts:A:-");
    return sam;
}

const std::string kPooled = bed_line("chrB", 1100, 1300, 0, '+') + bed_line("chrB", 9050, 9150, 1, '+') +
                            bed_line("chrA", 2030, 2430, 2, '-') + bed_line("chrA", 2030, 2530, 3, '-') +
                            bed_line("chrA", 2560, 2860, 4, '-') + bed_line("chrA", 3540, 3640, 5, '-') +
                            bed_line("chrA", 7050, 7150, 6, '-');

}  // namespace

TEST_CASE("write_read_junctions: introns of primary alignments with MAPQ >= 1, strand by majority, genome order") {
    const testutil::TempBam tmp("junctions", reads());
    std::ostringstream out;
    BamReader bam(tmp.path());
    const JunctionStats s = write_read_junctions(std::span(&bam, 1), out);
    CHECK(out.str() == kExpected);
    CHECK(s.junctions == 5);
    CHECK(s.alignments == 10);   // every primary MAPQ >= 1 alignment but `deletion`
}

TEST_CASE("write_read_junctions writes nothing without introns") {
    const testutil::TempBam tmp("junctions_none", std::string(kSamHeader) + sam_line("a", 0, "chrA", 1001, 60, "30M"));
    std::ostringstream out;
    BamReader bam(tmp.path());
    CHECK(write_read_junctions(std::span(&bam, 1), out).junctions == 0);
    CHECK(out.str().empty());
}

TEST_CASE("write_read_junctions pools the BAMs: one list, strand by majority over the alignments of all") {
    const testutil::TempBam a("junctions_pool_a", reads());
    const testutil::TempBam b("junctions_pool_b", other_reads());
    std::vector<BamReader> bams;
    bams.emplace_back(a.path());
    bams.emplace_back(b.path());
    std::ostringstream out;
    const JunctionStats s = write_read_junctions(bams, out);
    CHECK(out.str() == kPooled);
    CHECK(s.junctions == 7);
    CHECK(s.alignments == 14);
}

TEST_CASE("write_read_junctions rejects BAMs with different contigs") {
    const testutil::TempBam a("junctions_contigs_a", reads());
    const testutil::TempBam b("junctions_contigs_b",
                              "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrA\tLN:5000000\n@SQ\tSN:chrB\tLN:5000000\n" +
                                  sam_line("x", 0, "chrA", 1001, 60, "30M100N30M", "ts:A:+"));
    std::vector<BamReader> bams;
    bams.emplace_back(a.path());
    bams.emplace_back(b.path());
    std::ostringstream out;
    CHECK_THROWS_AS(write_read_junctions(bams, out), std::runtime_error);
}

TEST_CASE("freddie-core junctions writes the BED to -o or stdout and fails on a missing file") {
    const testutil::TempBam tmp("junctions_cli", reads());
    const std::filesystem::path bed = tmp.dir() / "out.bed";
    const std::filesystem::path stdout_bed = tmp.dir() / "stdout.bed";
    REQUIRE(freddie_core("junctions -b " + tmp.path().string() + " -o " + bed.string() + " 2> /dev/null") == 0);
    REQUIRE(freddie_core("junctions -b " + tmp.path().string() + " > " + stdout_bed.string() + " 2> /dev/null") == 0);
    CHECK(slurp(bed) == kExpected);
    CHECK(slurp(stdout_bed) == kExpected);
    CHECK(freddie_core("junctions -b " + (tmp.dir() / "missing.bam").string() + " > /dev/null 2>&1") != 0);
}

TEST_CASE("freddie-core junctions pools repeated -b BAMs") {
    const testutil::TempBam a("junctions_cli_pool_a", reads());
    const testutil::TempBam b("junctions_cli_pool_b", other_reads());
    const std::filesystem::path bed = a.dir() / "pooled.bed";
    REQUIRE(freddie_core("junctions -b " + a.path().string() + " -b " + b.path().string() + " -o " + bed.string() +
                         " 2> /dev/null") == 0);
    CHECK(slurp(bed) == kPooled);
}
