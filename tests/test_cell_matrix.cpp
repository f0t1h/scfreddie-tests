// Cell x locus molecule counts: one count per distinct (locus, barcode, UMI); loci are tints.
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <doctest/doctest.h>

#include "bam_reader.hpp"
#include "cell_matrix.hpp"
#include "pipeline.hpp"
#include "sam_bam.hpp"

using namespace freddie;

namespace {

std::string bases(size_t n) { return std::string(n, 'C'); }

std::string sam_line(const std::string& name, const std::string& contig, int pos, const std::string& cigar, size_t qlen,
                     const std::string& tags = "") {
    return name + "\t0\t" + contig + "\t" + std::to_string(pos) + "\t60\t" + cigar + "\t*\t0\t0\t" + bases(qlen) + "\t*" +
           (tags.empty() ? "" : "\t" + tags) + "\n";
}

std::string tags(const std::string& cb, const std::string& ub) { return "CB:Z:" + cb + "\tUB:Z:" + ub; }

const char* kSamHeader = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrA\tLN:5000000\n@SQ\tSN:chrS\tLN:1000\n";

std::string slurp(const std::filesystem::path& p) {
    std::ifstream in(p);
    std::stringstream s;
    s << in.rdbuf();
    return s.str();
}

std::string matrix_text(const CellMatrix& m) {
    std::ostringstream out;
    m.write_matrix(out);
    return out.str();
}

}  // namespace

TEST_CASE("CellMatrix numbers barcodes by first appearance") {
    CellMatrix m;
    CHECK(m.barcode_id("GGG") == 0);
    CHECK(m.barcode_id("AAA") == 1);
    CHECK(m.barcode_id("GGG") == 0);
    CHECK(m.n_barcodes() == 2);
    std::ostringstream out;
    m.write_barcodes(out);
    CHECK(out.str() == "GGG\nAAA\n");
}

TEST_CASE("CellMatrix counts each distinct barcode and UMI of a locus once") {
    CellMatrix m;
    const uint32_t c0 = m.barcode_id("cell0");
    const uint32_t c1 = m.barcode_id("cell1");

    // Locus 0: cell1 has one molecule seen three times and a second one; cell0 has the first UMI too.
    std::vector<TaggedRead> locus0 = {{c1, "ACGT"}, {c0, "ACGT"}, {c1, "ACGT"}, {c1, "TTTT"}, {c1, "ACGT"}};
    CHECK(m.add_locus(locus0) == 3);
    // Locus 1: no counted read: a row without entries.
    CHECK(m.add_locus({}) == 0);
    // Locus 2: the same barcode and UMI as in locus 0 is another molecule there.
    std::vector<TaggedRead> locus2 = {{c1, "ACGT"}};
    CHECK(m.add_locus(locus2) == 1);

    CHECK(m.n_loci() == 3);
    CHECK(m.n_entries() == 3);
    CHECK(matrix_text(m) == "%%MatrixMarket matrix coordinate integer general\n%\n3 2 3\n"
                            "1 1 1\n"
                            "1 2 2\n"
                            "3 2 1\n");
}

TEST_CASE("CellMatrix compares UMIs as text: a prefix or one different base is another molecule") {
    CellMatrix m;
    const uint32_t c = m.barcode_id("cell");
    std::vector<TaggedRead> reads = {{c, "ACGT"}, {c, "ACG"}, {c, "ACGA"}, {c, "ACGT"}};
    CHECK(m.add_locus(reads) == 3);
}

TEST_CASE("write_cell_matrix: loci are tints, untagged reads shape tints but are not counted") {
    // chrA: tint 0 = reads x and z, which share the block at 1000; read y lies in x's intron, in the same overlap
    //       group, and is tint 1; a far read w is tint 2 and has no UMI; a far read v is tint 3 and has no tags.
    // chrS: under --contig-min-len, not read.
    const std::string sam = std::string(kSamHeader) +
                            sam_line("x", "chrA", 1001, "50M1950N50M", 100, tags("c1", "AAAA")) +
                            sam_line("z", "chrA", 1011, "40M", 40, tags("c2", "AAAA")) +
                            sam_line("y", "chrA", 2001, "50M", 50, tags("c1", "AAAA")) +
                            sam_line("y_copy", "chrA", 2003, "45M", 45, tags("c1", "AAAA")) +
                            sam_line("y_other", "chrA", 2005, "40M", 40, tags("c1", "CCCC")) +
                            sam_line("w", "chrA", 9001, "50M", 50, "CB:Z:c1") +
                            sam_line("v", "chrA", 20001, "50M", 50) +
                            sam_line("s", "chrS", 101, "50M", 50, tags("c3", "GGGG"));
    const testutil::TempBam tmp("cell_matrix", sam);
    const BamReader bam(tmp.path());
    PipelineParams params;
    params.bam = tmp.path();
    Progress progress;
    const std::filesystem::path prefix = tmp.dir() / "out";

    const CellMatrixStats st = write_cell_matrix(params, CellMatrixParams{}, bam, progress, prefix);
    CHECK(st.reads == 7);
    CHECK(st.without_cb == 1);
    CHECK(st.without_ub == 1);
    CHECK(st.counted == 5);
    CHECK(st.molecules == 4);
    CHECK(st.loci == 4);
    CHECK(st.barcodes == 2);
    CHECK(st.entries == 3);

    CHECK(slurp(prefix.string() + ".loci.tsv") == "locus_id\tcontig\tstart\tend\tstrand\tread_support\n"
                                                  "chrA_0\tchrA\t1000\t3050\t.\t2\n"
                                                  "chrA_1\tchrA\t2000\t2050\t.\t3\n"
                                                  "chrA_2\tchrA\t9000\t9050\t.\t0\n"
                                                  "chrA_3\tchrA\t20000\t20050\t.\t0\n");
    CHECK(slurp(prefix.string() + ".barcodes.tsv") == "c1\nc2\n");
    CHECK(slurp(prefix.string() + ".matrix.mtx") == "%%MatrixMarket matrix coordinate integer general\n%\n4 2 3\n"
                                                    "1 1 1\n"
                                                    "1 2 1\n"
                                                    "2 1 2\n");

    // The loci are the tints `run` and `split` make, with the same ids.
    const CellTypeTable cts;
    std::vector<uint32_t> tids;
    std::vector<size_t> sizes;
    for_each_tint(params, bam, cts, progress, [&](Tint&& tint) {
        tids.push_back(tint.tid);
        sizes.push_back(tint.reads.size());
    });
    CHECK(tids == std::vector<uint32_t>({0, 1, 2, 3}));
    CHECK(sizes == std::vector<size_t>({2, 3, 1, 1}));
}

TEST_CASE("write_cell_matrix reads other tag names") {
    const std::string sam = std::string(kSamHeader) +
                            sam_line("a", "chrA", 1001, "50M", 50, "XC:Z:c1\tXM:Z:AAAA\tCB:Z:ignored\tUB:Z:ignored") +
                            sam_line("b", "chrA", 1011, "50M", 50, "XC:Z:c1\tXM:Z:AAAA");
    const testutil::TempBam tmp("cell_matrix_tags", sam);
    const BamReader bam(tmp.path());
    PipelineParams params;
    params.bam = tmp.path();
    Progress progress;
    const std::filesystem::path prefix = tmp.dir() / "out";
    const CellMatrixStats st = write_cell_matrix(params, CellMatrixParams{"XC", "XM"}, bam, progress, prefix);
    CHECK(st.counted == 2);
    CHECK(st.molecules == 1);
    CHECK(slurp(prefix.string() + ".barcodes.tsv") == "c1\n");
}

TEST_CASE("write_cell_matrix fails and writes nothing when no read carries both tags") {
    const std::string sam = std::string(kSamHeader) + sam_line("a", "chrA", 1001, "50M", 50, "CB:Z:c1") +
                            sam_line("b", "chrA", 1011, "50M", 50);
    const testutil::TempBam tmp("cell_matrix_untagged", sam);
    const BamReader bam(tmp.path());
    PipelineParams params;
    params.bam = tmp.path();
    Progress progress;
    const std::filesystem::path prefix = tmp.dir() / "out";
    CHECK_THROWS_AS((void)write_cell_matrix(params, CellMatrixParams{}, bam, progress, prefix), std::runtime_error);
    CHECK_FALSE(std::filesystem::exists(prefix.string() + ".loci.tsv"));
    CHECK_FALSE(std::filesystem::exists(prefix.string() + ".barcodes.tsv"));
    CHECK_FALSE(std::filesystem::exists(prefix.string() + ".matrix.mtx"));
}

TEST_CASE("write_cell_matrix refuses the --legacy tints") {
    const std::string sam = std::string(kSamHeader) + sam_line("a", "chrA", 1001, "50M", 50, tags("c1", "AAAA"));
    const testutil::TempBam tmp("cell_matrix_legacy", sam);
    const BamReader bam(tmp.path());
    PipelineParams params;
    params.bam = tmp.path();
    params.legacy = true;
    Progress progress;
    CHECK_THROWS_AS((void)write_cell_matrix(params, CellMatrixParams{}, bam, progress, tmp.dir() / "out"),
                    std::invalid_argument);
}
