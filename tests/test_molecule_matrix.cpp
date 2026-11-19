// `run --molecule-matrix-output`: cell x isoform molecule counts (isoforms.tsv, barcodes.tsv, matrix.mtx), one row
// per isoform in the order of the GTF and with its values, each row summing to the isoform's molecule_support.
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <regex>
#include <sstream>
#include <string>
#include <sys/wait.h>
#include <vector>

#include <doctest/doctest.h>

#include "bam_reader.hpp"
#include "cell_matrix.hpp"
#include "celltypes.hpp"
#include "molecules.hpp"
#include "pipeline.hpp"
#include "sam_bam.hpp"

using namespace freddie;

namespace {

// A read of two 50-base exons 1000 bases apart.
std::string sam_line(const std::string& name, const std::string& contig, int pos, const std::string& tags) {
    return name + "\t0\t" + contig + "\t" + std::to_string(pos) + "\t60\t50M1000N50M\t*\t0\t0\t" + std::string(100, 'C') +
           "\t*" + (tags.empty() ? "" : "\t" + tags) + "\n";
}

std::string tags(const std::string& cb, const std::string& ub) { return "CB:Z:" + cb + "\tUB:Z:" + ub; }

// Contig chrB comes first in the BAM and second in a sorted GTF.
const char* kSamHeader = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrB\tLN:5000000\n@SQ\tSN:chrA\tLN:5000000\n";

// Three isoforms.
//   chrB:          cell c2 twice with one UMI, cell c1 once                     -> 3 reads, 2 molecules
//   chrA, first:   cell c1 with a UMI, a copy with a substituted base and an unrelated UMI; cell c2 with the
//                  first UMI; one untagged read                                   -> 5 reads, 4 counted, 3 molecules
//   chrA, second:  no read with both tags                                         -> 3 reads, nothing counted
// Barcodes in the order first seen: c2, c1.
std::string three_isoforms() {
    return std::string(kSamHeader) + sam_line("z1", "chrB", 1001, tags("c2", "GGGGCCCC")) +
           sam_line("z2", "chrB", 1001, tags("c2", "GGGGCCCC")) + sam_line("z3", "chrB", 1001, tags("c1", "GGGGCCCC")) +
           sam_line("a1", "chrA", 1001, tags("c1", "ACGTTGCA")) + sam_line("a2", "chrA", 1001, tags("c1", "ACGATGCA")) +
           sam_line("a3", "chrA", 1001, tags("c1", "TTTTTTTT")) + sam_line("a4", "chrA", 1001, tags("c2", "ACGTTGCA")) +
           sam_line("a5", "chrA", 1001, "") + sam_line("b1", "chrA", 100001, "CB:Z:c1") +
           sam_line("b2", "chrA", 100001, "UB:Z:ACGTTGCA") + sam_line("b3", "chrA", 100001, "");
}

std::string untagged() {
    return std::string(kSamHeader) + sam_line("z1", "chrB", 1001, "") + sam_line("z2", "chrB", 1001, "") +
           sam_line("z3", "chrB", 1001, "");
}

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

// The row file a GTF implies: one line per transcript record, in its order, with its coordinates.
std::string rows_of(const std::string& gtf) {
    std::string out = "transcript_id\tcontig\tstart\tend\tstrand\tread_support\tmolecule_support\tmolecule_support_reads\n";
    std::istringstream in(gtf);
    const auto attribute = [](const std::string& attrs, const std::string& name) {
        std::smatch m;
        return std::regex_search(attrs, m, std::regex(name + " \"([^\"]*)\"")) ? m[1].str() : std::string("0");
    };
    for (std::string line; std::getline(in, line);) {
        std::vector<std::string> f;
        std::istringstream fields(line);
        for (std::string x; std::getline(fields, x, '\t');) f.push_back(x);
        if (f.size() != 9 || f[2] != "transcript") continue;
        out += attribute(f[8], "transcript_id") + "\t" + f[0] + "\t" + f[3] + "\t" + f[4] +
               "\t" + f[6] + "\t" + attribute(f[8], "read_support") + "\t" + attribute(f[8], "molecule_support") + "\t" +
               attribute(f[8], "molecule_support_reads") + "\n";
    }
    return out;
}

std::string first_column(const std::string& tsv) {
    std::string out;
    std::istringstream in(tsv);
    for (std::string line; std::getline(in, line);) out += line.substr(0, line.find('\t')) + "\n";
    return out;
}

}  // namespace

TEST_CASE("CountMatrix writes rows in the order begun, empty rows included") {
    CountMatrix m;
    m.begin_row();
    m.add(0, 2);
    m.add(3, 1);
    m.begin_row();
    m.begin_row();
    m.add(1, 5);
    CHECK(m.n_rows() == 3);
    CHECK(m.n_entries() == 3);
    std::ostringstream out;
    m.write(out, 4);
    CHECK(out.str() == "%%MatrixMarket matrix coordinate integer general\n%\n3 4 3\n1 1 2\n1 4 1\n3 2 5\n");
}

TEST_CASE("run_pipeline: the molecules of an isoform per barcode sum to its molecule_support") {
    const testutil::TempBam tmp("molecule_matrix_lib", three_isoforms());
    BamReader bam(tmp.path());
    const CellTypeTable cts;
    PipelineParams params;
    params.bam = tmp.path();
    params.iso.count_cell_molecules = true;
    Progress progress;
    std::vector<IsoformOutput> isoforms;
    const BarcodeTable barcodes = run_pipeline(params, bam, cts, progress, [&](TintOutput&& t) {
        for (IsoformOutput& iso : t.isoforms) isoforms.push_back(std::move(iso));
    });
    CHECK(barcodes.names() == std::vector<std::string>{"c2", "c1"});
    REQUIRE(isoforms.size() == 3);

    std::string gtf, rows = std::string(kIsoformRowsHeader);
    for (const IsoformOutput& iso : isoforms) {
        gtf += iso.gtf;
        rows += iso.matrix_row;
    }
    CHECK(rows == rows_of(gtf));
    const auto counts = [&](size_t i) {
        std::vector<std::pair<uint32_t, uint32_t>> out;
        for (const CellCount& c : isoforms[i].cell_molecules) out.emplace_back(c.barcode, c.molecules);
        return out;
    };
    CHECK(counts(0) == std::vector<std::pair<uint32_t, uint32_t>>{{0, 1}, {1, 1}});   // chrB: c2 one molecule, c1 one
    CHECK(counts(1) == std::vector<std::pair<uint32_t, uint32_t>>{{0, 1}, {1, 2}});   // chrA: c2 one, c1 two
    CHECK(counts(2).empty());
    CHECK(isoforms[0].gtf.find("read_support \"3\"; molecule_support \"2\"; molecule_support_reads \"3\";") != std::string::npos);
    CHECK(isoforms[1].gtf.find("read_support \"5\"; molecule_support \"3\"; molecule_support_reads \"4\";") != std::string::npos);
    CHECK(isoforms[2].gtf.find("molecule_support") == std::string::npos);
}

TEST_CASE("run_pipeline keeps no molecules per barcode unless asked, and none under --legacy") {
    const testutil::TempBam tmp("molecule_matrix_off", three_isoforms());
    BamReader bam(tmp.path());
    const CellTypeTable cts;
    for (const bool legacy : {false, true}) {
        PipelineParams params;
        params.bam = tmp.path();
        params.mode = legacy ? Mode::legacy : Mode::current;
        params.iso.count_cell_molecules = legacy;   // asked for under --legacy: there is nothing to count
        Progress progress;
        size_t n = 0;
        const BarcodeTable barcodes = run_pipeline(params, bam, cts, progress, [&](TintOutput&& t) {
            for (const IsoformOutput& iso : t.isoforms) {
                ++n;
                CHECK(iso.cell_molecules.empty());
            }
        });
        CHECK(n == 3);
        CHECK(barcodes.size() == (legacy ? 0 : 2));
    }
}

TEST_CASE("freddie-core run --molecule-matrix-output writes the three files and leaves the GTF and read names as they are") {
    const testutil::TempBam tmp("molecule_matrix_cli", three_isoforms());
    const std::string bam = tmp.path().string();
    const auto out = [&](const char* name) { return (tmp.dir() / name).string(); };

    REQUIRE(freddie_core("run -b " + bam + " -o " + out("plain.gtf") + " --readnames-output " + out("plain.reads.tsv") +
                         " --no-progress") == 0);
    REQUIRE(freddie_core("run -b " + bam + " -o " + out("m.gtf") + " --readnames-output " + out("m.reads.tsv") +
                         " --molecule-matrix-output " + out("m") + " --no-progress") == 0);
    CHECK(slurp(out("m.gtf")) == slurp(out("plain.gtf")));
    CHECK(slurp(out("m.reads.tsv")) == slurp(out("plain.reads.tsv")));

    CHECK(slurp(out("m.isoforms.tsv")) == rows_of(slurp(out("m.gtf"))));
    CHECK(first_column(slurp(out("m.isoforms.tsv"))) == "transcript_id\nchrB_0_0\nchrA_1_0\nchrA_2_0\n");
    // start and end as in the GTF: 1-based, inclusive (the reads start at 1001 and span 50 + 1000 + 50 bases)
    CHECK(slurp(out("m.isoforms.tsv")).find("chrB_0_0\tchrB\t1001\t2100\t") != std::string::npos);
    CHECK_FALSE(std::filesystem::exists(out("m.loci.tsv")));
    CHECK(slurp(out("m.barcodes.tsv")) == "c2\nc1\n");
    CHECK(slurp(out("m.matrix.mtx")) == "%%MatrixMarket matrix coordinate integer general\n%\n3 2 4\n"
                                        "1 1 1\n"
                                        "1 2 1\n"
                                        "2 1 1\n"
                                        "2 2 2\n");

    // the columns are those of putagene on the same BAM
    REQUIRE(freddie_core("putagene -b " + bam + " -o " + out("p") + " --no-progress") == 0);
    CHECK(slurp(out("p.barcodes.tsv")) == slurp(out("m.barcodes.tsv")));
}

TEST_CASE("freddie-core run --molecule-matrix-output with --sort-output: the rows follow the sorted GTF") {
    const testutil::TempBam tmp("molecule_matrix_sorted", three_isoforms());
    const std::string bam = tmp.path().string();
    const auto out = [&](const char* name) { return (tmp.dir() / name).string(); };
    REQUIRE(freddie_core("run -b " + bam + " -o " + out("s.gtf") + " --sort-output --molecule-matrix-output " + out("s") +
                         " --no-progress") == 0);
    CHECK(slurp(out("s.isoforms.tsv")) == rows_of(slurp(out("s.gtf"))));
    CHECK(first_column(slurp(out("s.isoforms.tsv"))) == "transcript_id\nchrA_1_0\nchrA_2_0\nchrB_0_0\n");
    CHECK(slurp(out("s.barcodes.tsv")) == "c2\nc1\n");
    CHECK(slurp(out("s.matrix.mtx")) == "%%MatrixMarket matrix coordinate integer general\n%\n3 2 4\n"
                                        "1 1 1\n"
                                        "1 2 2\n"
                                        "3 1 1\n"
                                        "3 2 1\n");
}

TEST_CASE("freddie-core run --molecule-matrix-output is refused with --legacy and where it cannot be written") {
    const testutil::TempBam tmp("molecule_matrix_refused", three_isoforms());
    const std::string bam = tmp.path().string();
    const auto out = [&](const char* name) { return (tmp.dir() / name).string(); };

    CHECK(freddie_core("run -b " + bam + " -o " + out("l.gtf") + " --legacy --molecule-matrix-output " + out("l") +
                       " --no-progress") != 0);
    CHECK_FALSE(std::filesystem::exists(out("l.gtf")));
    CHECK_FALSE(std::filesystem::exists(out("l.matrix.mtx")));

    CHECK(freddie_core("run -b " + bam + " -o " + out("d.gtf") + " --molecule-matrix-output " + out("no_such_dir/d") +
                       " --no-progress") != 0);
    CHECK_FALSE(std::filesystem::exists(out("d.gtf")));
}

TEST_CASE("freddie-core run --molecule-matrix-output fails without tagged reads, after writing the GTF") {
    const testutil::TempBam tmp("molecule_matrix_untagged", untagged());
    const std::string bam = tmp.path().string();
    const auto out = [&](const char* name) { return (tmp.dir() / name).string(); };
    REQUIRE(freddie_core("run -b " + bam + " -o " + out("plain.gtf") + " --no-progress") == 0);
    CHECK(freddie_core("run -b " + bam + " -o " + out("u.gtf") + " --molecule-matrix-output " + out("u") + " --no-progress") != 0);
    CHECK(slurp(out("u.gtf")) == slurp(out("plain.gtf")));
    CHECK(slurp(out("u.gtf")).find("\ttranscript\t") != std::string::npos);
    CHECK_FALSE(std::filesystem::exists(out("u.isoforms.tsv")));
    CHECK_FALSE(std::filesystem::exists(out("u.barcodes.tsv")));
    CHECK_FALSE(std::filesystem::exists(out("u.matrix.mtx")));
}
