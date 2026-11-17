// The `freddie-core putagene` command line, run as a process on a small BAM.
#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <sys/wait.h>

#include <doctest/doctest.h>

#include "sam_bam.hpp"

namespace {

std::string bases(size_t n) { return std::string(n, 'C'); }

std::string sam_line(const std::string& name, int pos, const std::string& tags) {
    return name + "\t0\tchrA\t" + std::to_string(pos) + "\t60\t50M\t*\t0\t0\t" + bases(50) + "\t*" +
           (tags.empty() ? "" : "\t" + tags) + "\n";
}

const char* kSamHeader = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrA\tLN:5000000\n";

// Two tints: reads a and b (one molecule of cell c1, one of c2), and read c far away (cell c1).
std::string two_tints(const std::string& cb = "CB", const std::string& ub = "UB") {
    const auto tags = [&](const std::string& c, const std::string& u) { return cb + ":Z:" + c + "\t" + ub + ":Z:" + u; };
    return std::string(kSamHeader) + sam_line("a", 1001, tags("c1", "AAAA")) + sam_line("b", 1011, tags("c2", "AAAA")) +
           sam_line("c", 9001, tags("c1", "AAAA"));
}

// Exit status of `freddie-core <args>`, output discarded.
int freddie_core(const std::string& args) {
    const std::string cmd = std::string(FREDDIE_CORE_BIN) + " " + args + " > /dev/null 2>&1";
    const int status = std::system(cmd.c_str());
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

std::string slurp(const std::filesystem::path& p) {
    std::ifstream in(p);
    std::stringstream s;
    s << in.rdbuf();
    return s.str();
}

size_t lines(const std::filesystem::path& p) {
    const std::string text = slurp(p);
    return static_cast<size_t>(std::count(text.begin(), text.end(), '\n'));
}

}  // namespace

TEST_CASE("putagene writes the three files, with one locus per tint of split") {
    const testutil::TempBam tmp("cli", two_tints());
    const std::string bam = tmp.path().string();
    const std::string prefix = (tmp.dir() / "out").string();

    REQUIRE(freddie_core("putagene -b " + bam + " -o " + prefix + " --no-progress") == 0);
    CHECK(slurp(prefix + ".loci.tsv") == "locus_id\tcontig\tstart\tend\tstrand\tread_support\n"
                                         "chrA_0\tchrA\t1000\t1060\t.\t2\n"
                                         "chrA_1\tchrA\t9000\t9050\t.\t1\n");
    CHECK(slurp(prefix + ".barcodes.tsv") == "c1\nc2\n");
    CHECK(slurp(prefix + ".matrix.mtx") == "%%MatrixMarket matrix coordinate integer general\n%\n2 2 3\n"
                                           "1 1 1\n"
                                           "1 2 1\n"
                                           "2 1 1\n");

    const std::string jsonl = (tmp.dir() / "tints.jsonl").string();
    REQUIRE(freddie_core("split -b " + bam + " -o " + jsonl + " --no-progress") == 0);
    CHECK(lines(jsonl) == lines(prefix + ".loci.tsv") - 1);
}

TEST_CASE("putagene counts a copy whose UMI was read with one error once") {
    // One cell, one tint: a UMI, a copy with a substituted base, a copy with a lost base, and an unrelated UMI.
    const std::string sam = std::string(kSamHeader) + sam_line("a", 1001, "CB:Z:c1\tUB:Z:ACGTTGCA") +
                            sam_line("b", 1003, "CB:Z:c1\tUB:Z:ACGATGCA") + sam_line("c", 1005, "CB:Z:c1\tUB:Z:ACTTGCAT") +
                            sam_line("d", 1007, "CB:Z:c1\tUB:Z:TTTTTTTT");
    const testutil::TempBam tmp("cli_umi", sam);
    const std::string prefix = (tmp.dir() / "out").string();
    REQUIRE(freddie_core("putagene -b " + tmp.path().string() + " -o " + prefix + " --no-progress") == 0);
    CHECK(slurp(prefix + ".matrix.mtx") == "%%MatrixMarket matrix coordinate integer general\n%\n1 1 1\n"
                                           "1 1 2\n");
    CHECK(slurp(prefix + ".loci.tsv") == "locus_id\tcontig\tstart\tend\tstrand\tread_support\n"
                                         "chrA_0\tchrA\t1000\t1056\t.\t4\n");
}

TEST_CASE("putagene takes other tag names and rejects names that are not two characters") {
    const testutil::TempBam tmp("cli_tags", two_tints("XC", "XM"));
    const std::string bam = tmp.path().string();
    const std::string prefix = (tmp.dir() / "out").string();
    CHECK(freddie_core("putagene -b " + bam + " -o " + prefix + " --cb-tag XC --ub-tag XM --no-progress") == 0);
    CHECK(slurp(prefix + ".barcodes.tsv") == "c1\nc2\n");
    CHECK(freddie_core("putagene -b " + bam + " -o " + prefix + " --cb-tag C") != 0);
    CHECK(freddie_core("putagene -b " + bam + " -o " + prefix + " --ub-tag UMI") != 0);
}

TEST_CASE("putagene fails without writing files when the reads carry no barcode and UMI") {
    const testutil::TempBam tmp("cli_untagged", std::string(kSamHeader) + sam_line("a", 1001, "") + sam_line("b", 1011, "CB:Z:c1"));
    const std::string prefix = (tmp.dir() / "out").string();
    CHECK(freddie_core("putagene -b " + tmp.path().string() + " -o " + prefix + " --no-progress") == 1);
    CHECK_FALSE(std::filesystem::exists(prefix + ".loci.tsv"));
    CHECK_FALSE(std::filesystem::exists(prefix + ".matrix.mtx"));
}

TEST_CASE("putagene needs an output prefix and has none of the removed or unrelated options") {
    const testutil::TempBam tmp("cli_options", two_tints());
    const std::string base = "putagene -b " + tmp.path().string();
    const std::string with_prefix = base + " -o " + (tmp.dir() / "out").string();
    CHECK(freddie_core(base) != 0);   // no -o
    for (const char* option : {"--dedup", "--dedup-mode longest", "--use-strand", "--merge 20", "--min-locus-reads 3",
                               "--min-mapq 0", "--legacy", "--rname-to-celltypes x.tsv", "--polyA-min-len 10", "-t 4"}) {
        CAPTURE(option);
        CHECK(freddie_core(with_prefix + " " + option) != 0);
    }
    // The options that shape tints are those of run.
    CHECK(freddie_core(with_prefix + " --contig chrA --contig-min-len 1000 --cigar-max-del 20 --no-progress") == 0);
}
