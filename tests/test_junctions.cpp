// `freddie-core junctions`: the BED12 junction list of the second alignment pass (primary alignments with
// MAPQ >= 1, every N operation, transcript strand by majority, '+' unless more reads are '-'; genome order).
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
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
    sam += sam_line("tie_minus", 16, "chrB", 1001, 60, "100M200N100M", "ts:A:+");         // reverse: -
    sam += sam_line("deletion", 0, "chrB", 5001, 60, "50M20D50M", "ts:A:-");              // D is not an intron
    sam += sam_line("rev_rev", 16, "chrB", 9001, 60, "20M10D20M100N20M2I20M", "ts:A:-");  // reverse of -: +
    // chrA
    sam += sam_line("minus1", 0, "chrA", 2001, 60, "30M500N30M300N30M", "ts:A:-");
    sam += sam_line("minus2", 16, "chrA", 2001, 60, "30M500N30M", "ts:A:+");
    sam += sam_line("plus1", 0, "chrA", 2001, 60, "30M500N30M", "ts:A:+");
    sam += sam_line("shorter", 0, "chrA", 2001, 60, "30M400N30M", "ts:A:+");
    sam += sam_line("no_ts", 16, "chrA", 3001, 60, "10S40M100N40M5H");                    // no vote: +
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
const std::string kExpected = bed_line("chrB", 1100, 1300, 0, '+') + bed_line("chrB", 9050, 9150, 1, '+') +
                              bed_line("chrA", 2030, 2430, 2, '+') + bed_line("chrA", 2030, 2530, 3, '-') +
                              bed_line("chrA", 2560, 2860, 4, '-') + bed_line("chrA", 3040, 3140, 5, '+') +
                              bed_line("chrA", 3540, 3640, 6, '-');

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

}  // namespace

TEST_CASE("write_read_junctions: introns of primary alignments with MAPQ >= 1, strand by majority, genome order") {
    const testutil::TempBam tmp("junctions", reads());
    std::ostringstream out;
    BamReader bam(tmp.path());
    const JunctionStats s = write_read_junctions(bam, out);
    CHECK(out.str() == kExpected);
    CHECK(s.junctions == 7);
    CHECK(s.alignments == 10);   // every primary MAPQ >= 1 alignment but `deletion`
}

TEST_CASE("write_read_junctions writes nothing without introns") {
    const testutil::TempBam tmp("junctions_none", std::string(kSamHeader) + sam_line("a", 0, "chrA", 1001, 60, "30M"));
    std::ostringstream out;
    BamReader bam(tmp.path());
    CHECK(write_read_junctions(bam, out).junctions == 0);
    CHECK(out.str().empty());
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
