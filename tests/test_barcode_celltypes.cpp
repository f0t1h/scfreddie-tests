// `run --barcode-to-celltypes`: the cell types of a read come from its cell barcode, as a read-name table listing
// every primary alignment under its barcode's cell types would give them.
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <sys/wait.h>
#include <vector>

#include <doctest/doctest.h>

#include "celltypes.hpp"
#include "pipeline.hpp"
#include "sam_bam.hpp"

using namespace freddie;

namespace {

// A read of two 50-base exons 1000 bases apart.
std::string sam_line(const std::string& name, int flag, int pos, const std::string& tags) {
    return name + "\t" + std::to_string(flag) + "\tchrA\t" + std::to_string(pos) + "\t60\t50M1000N50M\t*\t0\t0\t" +
           std::string(100, 'C') + "\t*" + (tags.empty() ? "" : "\t" + tags) + "\n";
}

const char* kSamHeader = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrA\tLN:5000000\n";

// One isoform. Cell c1 (type A): a1-a4; cell c2 (types B and C): b1-b4; cell c3 (not in the barcode table): x1, x2;
// no barcode: u1, u2. `tag` names the barcode tag; the other one (CB or XC) holds a barcode of the wrong cell.
// A secondary alignment of a1 and a supplementary one of b1, elsewhere, carry another cell's barcode.
std::string reads(const std::string& tag = "CB") {
    const std::string other = tag == "CB" ? "XC" : "CB";
    const auto cell = [&](const std::string& c) { return tag + ":Z:" + c + "\t" + other + ":Z:c2\tUB:Z:AAAA"; };
    std::string sam = kSamHeader;
    for (const char* n : {"a1", "a2", "a3", "a4"}) sam += sam_line(n, 0, 1001, cell("c1"));
    for (const char* n : {"b1", "b2", "b3", "b4"}) sam += sam_line(n, 0, 1001, cell("c2"));
    sam += sam_line("x1", 0, 1001, cell("c3")) + sam_line("x2", 0, 1001, cell("c3"));
    sam += sam_line("u1", 0, 1001, "UB:Z:AAAA") + sam_line("u2", 0, 1001, "");
    sam += sam_line("a1", 256, 200001, cell("c2")) + sam_line("b1", 2048, 300001, cell("c1"));
    return sam;
}

const char* kBarcodeTable = "c1\tA\nc2\tB,C\nc9\tD\n";
// The same cell types per primary alignment.
const char* kReadTable = "a1\tA\na2\tA\na3\tA\na4\tA\nb1\tB,C\nb2\tB,C\nb3\tB,C\nb4\tB,C\n";

void write_file(const std::filesystem::path& p, const std::string& text) { std::ofstream(p) << text; }

std::string slurp(const std::filesystem::path& p) {
    std::ifstream in(p);
    std::stringstream s;
    s << in.rdbuf();
    return s.str();
}

// Exit status of `freddie-core <args>`; stderr into `err` when given.
int freddie_core(const std::string& args, const std::filesystem::path& err = "/dev/null") {
    const std::string cmd = std::string(FREDDIE_CORE_BIN) + " " + args + " > /dev/null 2> " + err.string();
    const int status = std::system(cmd.c_str());
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

// Cell types of each read of the tints, by read name.
std::map<std::string, std::string> cell_types_by_read(const PipelineParams& params, const CellTypeTable& cts) {
    BamReader bam(params.bam);
    Progress progress;
    std::map<std::string, std::string> out;
    for_each_tint(params, bam, cts, progress, [&](Tint&& tint) {
        for (const Read& r : tint.reads) {
            std::string types;
            for (const uint32_t id : cts.members(r.ct_set)) types += (types.empty() ? "" : ",") + std::string(cts.name(id));
            out[r.name] = types;
        }
    });
    return out;
}

}  // namespace

TEST_CASE("cell types by barcode: each read has those of its barcode, none without one in the table") {
    for (const std::string tag : {"CB", "XC"}) {
        CAPTURE(tag);
        const testutil::TempBam tmp("barcode_celltypes_" + tag, reads(tag));
        write_file(tmp.dir() / "barcodes.tsv", kBarcodeTable);
        write_file(tmp.dir() / "reads.tsv", kReadTable);
        PipelineParams params;
        params.bam = tmp.path();
        params.read.cb_tag = TagName(tag);

        const std::map<std::string, std::string> expected{
            {"a1", "A"}, {"a2", "A"}, {"a3", "A"}, {"a4", "A"}, {"b1", "B,C"}, {"b2", "B,C"},
            {"b3", "B,C"}, {"b4", "B,C"}, {"x1", ""}, {"x2", ""}, {"u1", ""}, {"u2", ""}};
        CHECK(cell_types_by_read(params, CellTypeTable::load(tmp.dir() / "barcodes.tsv", CellTypeKey::barcode)) ==
              expected);
        CHECK(cell_types_by_read(params, CellTypeTable::load(tmp.dir() / "reads.tsv")) == expected);
    }
}

TEST_CASE("run --barcode-to-celltypes writes what the equivalent --rname-to-celltypes writes") {
    for (const std::string tag : {"CB", "XC"}) {
        CAPTURE(tag);
        const testutil::TempBam tmp("barcode_celltypes_cli_" + tag, reads(tag));
        const std::filesystem::path d = tmp.dir();
        write_file(d / "barcodes.tsv", kBarcodeTable);
        write_file(d / "reads.tsv", kReadTable);
        const std::string common = "run -b " + tmp.path().string() + " --no-progress --cb-tag " + tag + " ";
        for (const std::string route : {"barcode", "rname"}) {
            const std::string table = route == "barcode" ? "--barcode-to-celltypes " + (d / "barcodes.tsv").string()
                                                         : "--rname-to-celltypes " + (d / "reads.tsv").string();
            REQUIRE(freddie_core(common + table + " -o " + (d / (route + ".gtf")).string() + " --readnames-output " +
                                 (d / (route + ".reads.tsv")).string() + " --compatible-readnames-output " +
                                 (d / (route + ".compat.tsv")).string()) == 0);
        }
        const std::string gtf = slurp(d / "barcode.gtf");
        CHECK(gtf.find("cell_types \"A,B,C,NA\"") != std::string::npos);
        CHECK(gtf == slurp(d / "rname.gtf"));
        CHECK(slurp(d / "barcode.reads.tsv") == slurp(d / "rname.reads.tsv"));
        CHECK(slurp(d / "barcode.compat.tsv") == slurp(d / "rname.compat.tsv"));
        CHECK_FALSE(slurp(d / "barcode.reads.tsv").empty());
    }
}

TEST_CASE("run reports how many reads have cell types from their barcode") {
    const testutil::TempBam tmp("barcode_celltypes_report", reads());
    write_file(tmp.dir() / "barcodes.tsv", kBarcodeTable);
    const std::filesystem::path err = tmp.dir() / "err.txt";
    REQUIRE(freddie_core("run -b " + tmp.path().string() + " --no-progress --barcode-to-celltypes " +
                             (tmp.dir() / "barcodes.tsv").string(),
                         err) == 0);
    CHECK(slurp(err).find("cell types: 8 of 12 reads have one (by barcode tag CB)") != std::string::npos);
}

TEST_CASE("--barcode-to-celltypes excludes --rname-to-celltypes and --legacy and needs an existing file") {
    const testutil::TempBam tmp("barcode_celltypes_refuse", reads());
    const std::filesystem::path d = tmp.dir();
    write_file(d / "barcodes.tsv", kBarcodeTable);
    write_file(d / "reads.tsv", kReadTable);
    const std::string run = "run -b " + tmp.path().string() + " --no-progress ";
    const std::filesystem::path err = d / "err.txt";

    CHECK(freddie_core(run + "--barcode-to-celltypes " + (d / "barcodes.tsv").string() + " --rname-to-celltypes " +
                           (d / "reads.tsv").string(),
                       err) != 0);
    CHECK(slurp(err).find("excludes") != std::string::npos);

    CHECK(freddie_core(run + "--legacy --barcode-to-celltypes " + (d / "barcodes.tsv").string(), err) == 1);
    CHECK(slurp(err).find("--barcode-to-celltypes cannot be used with --legacy") != std::string::npos);

    CHECK(freddie_core(run + "--barcode-to-celltypes " + (d / "missing.tsv").string(), err) != 0);
    // run only: the other subcommands take no barcode table
    CHECK(freddie_core("split -b " + tmp.path().string() + " --barcode-to-celltypes " + (d / "barcodes.tsv").string(),
                       err) != 0);
    CHECK(freddie_core(run + "--legacy --rname-to-celltypes " + (d / "reads.tsv").string()) == 0);
}
