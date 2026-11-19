// Molecules of an isoform in the GTF of `run`: distinct (cell barcode, UMI) among its reads, UMIs one sequencing
// error apart joined as in putagene, with the number of reads that were counted (those carrying both tags); the
// isoforms and their reads are the same with or without the tags.
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <optional>
#include <regex>
#include <sstream>
#include <string>
#include <sys/wait.h>
#include <utility>
#include <vector>

#include <doctest/doctest.h>

#include "bam_reader.hpp"
#include "celltypes.hpp"
#include "gtf.hpp"
#include "molecules.hpp"
#include "pipeline.hpp"
#include "sam_bam.hpp"

using namespace freddie;

namespace {

const char* kSamHeader = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrA\tLN:5000000\n";

// A read of two 50-base exons 1000 bases apart.
std::string sam_line(const std::string& name, int pos, const std::string& tags) {
    return name + "\t0\tchrA\t" + std::to_string(pos) + "\t60\t50M1000N50M\t*\t0\t0\t" + std::string(100, 'C') + "\t*" +
           (tags.empty() ? "" : "\t" + tags) + "\n";
}

// Two tints, one isoform each.
//   first:  five reads; cell c1 has a UMI, a copy of it read with one substituted base and an unrelated UMI;
//           cell c2 has the first UMI again; one read has no tags. Three molecules.
//   second: three reads, none with both tags.
std::string two_isoforms(const std::string& cb = "CB", const std::string& ub = "UB") {
    const auto tags = [&](const std::string& c, const std::string& u) { return cb + ":Z:" + c + "\t" + ub + ":Z:" + u; };
    return std::string(kSamHeader) + sam_line("a1", 1001, tags("c1", "ACGTTGCA")) + sam_line("a2", 1001, tags("c1", "ACGATGCA")) +
           sam_line("a3", 1001, tags("c1", "TTTTTTTT")) + sam_line("a4", 1001, tags("c2", "ACGTTGCA")) +
           sam_line("a5", 1001, "") + sam_line("b1", 100001, cb + ":Z:c1") + sam_line("b2", 100001, ub + ":Z:ACGTTGCA") +
           sam_line("b3", 100001, "");
}

std::string without_tags() {
    std::string sam = kSamHeader;
    for (const char* name : {"a1", "a2", "a3", "a4", "a5"}) sam += sam_line(name, 1001, "");
    for (const char* name : {"b1", "b2", "b3"}) sam += sam_line(name, 100001, "");
    return sam;
}

struct RunOutput {
    std::string gtf, readnames;
    uint64_t reads_untagged = 0;
};

RunOutput run(const std::filesystem::path& bam_path, PipelineParams params = {}) {
    params.bam = bam_path;
    BamReader bam(bam_path);
    const CellTypeTable cts;
    Progress progress;
    RunOutput out;
    run_pipeline(params, bam, cts, progress, [&](TintOutput&& t) {
        for (const IsoformOutput& iso : t.isoforms) {
            out.gtf += iso.gtf;
            out.readnames += iso.readnames;
        }
    });
    out.reads_untagged = progress.reads_untagged.load();
    return out;
}

// The attributes of the transcript records, in file order.
std::vector<std::string> transcript_attributes(const std::string& gtf) {
    std::vector<std::string> out;
    std::istringstream in(gtf);
    for (std::string line; std::getline(in, line);) {
        if (line.find("\ttranscript\t") != std::string::npos) out.push_back(line.substr(line.rfind('\t') + 1));
    }
    return out;
}

std::string without_molecule_support(const std::string& gtf) {
    return std::regex_replace(gtf, std::regex(" molecule_support(_reads)? \"[0-9]+\";"), "");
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

}  // namespace

TEST_CASE("BarcodeTable numbers barcodes in the order first seen") {
    BarcodeTable t;
    CHECK(t.id("c2") == 0);
    CHECK(t.id("c1") == 1);
    CHECK(t.id("c2") == 0);
    CHECK(t.size() == 2);
    CHECK(t.names() == std::vector<std::string>{"c2", "c1"});
}

TEST_CASE("MoleculeCounter counts per barcode, joining UMIs one error apart, and reports the barcodes in order") {
    std::vector<TaggedRead> reads = {{1, "ACGTTGCA"}, {0, "ACGTTGCA"}, {0, "ACGATGCA"}, {0, "TTTTTTTT"}, {0, "ACGTTGCA"}};
    MoleculeCounter counter;
    std::vector<std::pair<uint32_t, uint32_t>> per_barcode;
    const uint64_t n = counter.count(reads, [&](uint32_t barcode, uint32_t molecules) { per_barcode.emplace_back(barcode, molecules); });
    CHECK(n == 3);
    CHECK(per_barcode == std::vector<std::pair<uint32_t, uint32_t>>{{0, 2}, {1, 1}});
    CHECK(counter.n_umis() == 4);

    std::vector<TaggedRead> none;
    CHECK(counter.count(none) == 0);
    std::vector<TaggedRead> again = {{5, "AAAA"}, {5, "AAAA"}};
    CHECK(counter.count(again) == 1);   // nothing is carried over from the previous set
    CHECK(counter.n_umis() == 5);
}

TEST_CASE("append_gtf writes molecule_support and molecule_support_reads after read_support, and nothing new without a count") {
    Tint tint;
    tint.contig = "c";
    Isoform iso;
    iso.strand = '+';
    iso.exons = {{{100, 200}, 3.0}};
    iso.read_pos = {0, 1, 2};
    iso.cell_types = {"NA"};
    const std::string exon = "c\tfreddie\texon\t101\t200\t.\t+\t.\tgene_id \"c_0\"; transcript_id \"c_0_0\"; read_support \"3.00\"; "
                             "exon_number \"1\";\n";

    std::string plain;
    append_gtf(plain, tint, iso, gene_id(tint.contig, tint.tid), transcript_id(gene_id(tint.contig, tint.tid), iso.iid),
               std::nullopt);
    CHECK(plain == "c\tfreddie\ttranscript\t101\t200\t.\t+\t.\tgene_id \"c_0\"; transcript_id \"c_0_0\"; read_support \"3\"; "
                   "cell_types \"NA\";\n" + exon);

    std::string counted;
    append_gtf(counted, tint, iso, "c_0", "c_0_0", MoleculeSupport{1, 2});
    CHECK(counted == "c\tfreddie\ttranscript\t101\t200\t.\t+\t.\tgene_id \"c_0\"; transcript_id \"c_0_0\"; read_support \"3\"; "
                     "molecule_support \"1\"; molecule_support_reads \"2\"; cell_types \"NA\";\n" + exon);
    CHECK(without_molecule_support(counted) == plain);
}

TEST_CASE("run reports the molecules of each isoform and the reads counted; an isoform without tagged reads gets neither") {
    const testutil::TempBam tmp("molecule_support", two_isoforms());
    const RunOutput out = run(tmp.path());
    const std::vector<std::string> attrs = transcript_attributes(out.gtf);
    REQUIRE(attrs.size() == 2);
    // five reads, four of them tagged, three molecules
    CHECK(attrs[0] == "gene_id \"chrA_0\"; transcript_id \"chrA_0_0\"; read_support \"5\"; molecule_support \"3\"; "
                      "molecule_support_reads \"4\"; cell_types \"NA\";");
    CHECK(attrs[1] == "gene_id \"chrA_1\"; transcript_id \"chrA_1_0\"; read_support \"3\"; cell_types \"NA\";");
    CHECK(out.reads_untagged == 4);
}

TEST_CASE("run: copies of one molecule are three reads and one molecule; every read is counted when all are tagged") {
    const std::string sam = std::string(kSamHeader) + sam_line("a1", 1001, "CB:Z:c1\tUB:Z:ACGTTGCA") +
                            sam_line("a2", 1001, "CB:Z:c1\tUB:Z:ACGTTGCA") + sam_line("a3", 1001, "CB:Z:c1\tUB:Z:ACGTTGCA");
    const testutil::TempBam tmp("molecule_support_copies", sam);
    const RunOutput out = run(tmp.path());
    const std::vector<std::string> attrs = transcript_attributes(out.gtf);
    REQUIRE(attrs.size() == 1);
    CHECK(attrs[0] == "gene_id \"chrA_0\"; transcript_id \"chrA_0_0\"; read_support \"3\"; molecule_support \"1\"; "
                      "molecule_support_reads \"3\"; cell_types \"NA\";");
    CHECK(out.reads_untagged == 0);
}

TEST_CASE("run: the tags change nothing but the molecule_support attribute") {
    const testutil::TempBam tagged("molecule_support_tagged", two_isoforms());
    const testutil::TempBam untagged("molecule_support_untagged", without_tags());
    const RunOutput with = run(tagged.path());
    const RunOutput without = run(untagged.path());
    CHECK(without.gtf.find("molecule_support") == std::string::npos);
    CHECK(without.reads_untagged == 8);
    CHECK(with.gtf != without.gtf);
    CHECK(without_molecule_support(with.gtf) == without.gtf);
    CHECK(with.readnames == without.readnames);
}

TEST_CASE("run --legacy does not read the tags and writes no molecule_support") {
    const testutil::TempBam tagged("molecule_support_legacy", two_isoforms());
    const testutil::TempBam untagged("molecule_support_legacy_untagged", without_tags());
    PipelineParams params;
    params.mode = Mode::legacy;
    const RunOutput with = run(tagged.path(), params);
    const RunOutput without = run(untagged.path(), params);
    CHECK(transcript_attributes(with.gtf).size() == 2);
    CHECK(with.gtf == without.gtf);
    CHECK(with.readnames == without.readnames);
    CHECK(with.reads_untagged == 0);
}

TEST_CASE("run reads other tag names") {
    const testutil::TempBam tmp("molecule_support_tags", two_isoforms("XC", "XM"));
    CHECK(run(tmp.path()).gtf.find("molecule_support") == std::string::npos);   // no CB/UB in this BAM
    PipelineParams params;
    params.read.cb_tag = "XC";
    params.read.ub_tag = "XM";
    const std::vector<std::string> attrs = transcript_attributes(run(tmp.path(), params).gtf);
    REQUIRE(attrs.size() == 2);
    CHECK(attrs[0].find("read_support \"5\"; molecule_support \"3\"; molecule_support_reads \"4\";") != std::string::npos);
    CHECK(attrs[1].find("molecule_support") == std::string::npos);
}

TEST_CASE("freddie-core run: molecule_support by default, none under --legacy, tag options checked") {
    const testutil::TempBam tmp("molecule_support_cli", two_isoforms("XC", "XM"));
    const std::string bam = tmp.path().string();
    const auto out = [&](const char* name) { return (tmp.dir() / name).string(); };

    REQUIRE(freddie_core("run -b " + bam + " -o " + out("tags.gtf") + " --cb-tag XC --ub-tag XM --no-progress") == 0);
    const std::vector<std::string> attrs = transcript_attributes(slurp(out("tags.gtf")));
    REQUIRE(attrs.size() == 2);
    CHECK(attrs[0].find("read_support \"5\"; molecule_support \"3\"; molecule_support_reads \"4\";") != std::string::npos);

    REQUIRE(freddie_core("run -b " + bam + " -o " + out("default.gtf") + " --no-progress") == 0);
    CHECK(slurp(out("default.gtf")) == without_molecule_support(slurp(out("tags.gtf"))));

    REQUIRE(freddie_core("run -b " + bam + " -o " + out("legacy.gtf") + " --legacy --no-progress") == 0);
    REQUIRE(freddie_core("run -b " + bam + " -o " + out("legacy_tags.gtf") + " --legacy --cb-tag XC --ub-tag XM --no-progress") == 0);
    CHECK(slurp(out("legacy.gtf")).find("molecule_support") == std::string::npos);
    CHECK(slurp(out("legacy_tags.gtf")) == slurp(out("legacy.gtf")));

    CHECK(freddie_core("run -b " + bam + " -o " + out("bad.gtf") + " --cb-tag XCB --no-progress") != 0);
}
