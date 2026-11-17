// String aux tags, reads built from exons alone, and overlap groups streamed from a BAM.
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include <doctest/doctest.h>

#include "bam_reader.hpp"
#include "celltypes.hpp"
#include "pipeline.hpp"
#include "sam_bam.hpp"

using namespace freddie;

namespace {

std::string bases(size_t n, char c = 'C') { return std::string(n, c); }

// QNAME FLAG RNAME POS MAPQ CIGAR RNEXT PNEXT TLEN SEQ QUAL [tags]
std::string sam_line(const std::string& name, int flag, const std::string& contig, int pos, const std::string& cigar,
                     const std::string& seq, const std::string& tags = "") {
    return name + "\t" + std::to_string(flag) + "\t" + contig + "\t" + std::to_string(pos) + "\t60\t" + cigar +
           "\t*\t0\t0\t" + seq + "\t*" + (tags.empty() ? "" : "\t" + tags);
}

const char* kSamHeader = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrA\tLN:5000000\n@SQ\tSN:chrS\tLN:1000\n";

}  // namespace

TEST_CASE("aux_string returns string tags and nothing for absent or non-string tags") {
    const testutil::Record rec(sam_line("r1", 0, "chrA", 101, "20M", bases(20), "CB:Z:AAAC\tUB:Z:TTTG\tNM:i:3\tXE:Z:"));
    CHECK(aux_string(rec.get(), "CB") == "AAAC");
    CHECK(aux_string(rec.get(), "UB") == "TTTG");
    CHECK(aux_string(rec.get(), "XX").empty());   // absent
    CHECK(aux_string(rec.get(), "NM").empty());   // an integer, not a string
    CHECK(aux_string(rec.get(), "XE").empty());   // empty value
    CHECK_THROWS_AS((void)aux_string(rec.get(), "C"), std::runtime_error);
    CHECK_THROWS_AS((void)aux_string(rec.get(), "CBX"), std::runtime_error);
}

TEST_CASE("ReadBuilder::build_exons gives the strand, length and exons of build and nothing else") {
    const CellTypeTable cts;
    ReadBuilder builder(ReadParams{}, cts);
    // 5 clipped bases, two exons of 10 bp around a 100 bp intron, then a 15 bp polyA tail in the right clip.
    const testutil::Record rec(sam_line("tailed", 16, "chrA", 1001, "5S10M100N10M15S", bases(25) + bases(15, 'A')));
    const Read full = builder.build(rec.get());
    const Read light = builder.build_exons(rec.get());

    REQUIRE(full.exons.size() == 2);
    CHECK(full.has_tail(Side::right));
    CHECK(full.name == "tailed");

    CHECK(light.exons == full.exons);
    CHECK(light.exons[0].target == (Interval{1000, 1010}));
    CHECK(light.exons[1].target == (Interval{1110, 1120}));
    CHECK(light.strand == '-');
    CHECK(light.qlen == 40);
    CHECK(light.name.empty());
    CHECK_FALSE(light.has_tail(Side::left));
    CHECK_FALSE(light.has_tail(Side::right));
    CHECK(light.ct_set == 0);
}

TEST_CASE("ReadBuilder::build_exons names the read whose CIGAR and sequence disagree") {
    const CellTypeTable cts;
    ReadBuilder builder(ReadParams{}, cts);
    const testutil::Record rec(sam_line("no_seq", 0, "chrA", 101, "20M", "*"));
    try {
        (void)builder.build_exons(rec.get());
        FAIL("expected an error");
    } catch (const std::runtime_error& e) {
        CHECK(std::string(e.what()).find("no_seq") != std::string::npos);
    }
}

TEST_CASE("for_each_group streams the overlap groups of the selected contigs with consecutive read ids") {
    const std::string sam = std::string(kSamHeader) +
                            sam_line("a", 0, "chrA", 1001, "50M", bases(50)) + "\n" +
                            sam_line("a2", 256, "chrA", 1001, "50M", bases(50)) + "\n" +   // secondary: skipped
                            sam_line("b", 0, "chrA", 1041, "50M", bases(50)) + "\n" +      // overlaps a
                            sam_line("c", 0, "chrA", 9001, "50M", bases(50)) + "\n" +      // its own group
                            sam_line("s", 0, "chrS", 101, "50M", bases(50)) + "\n";        // contig under 1 Mb: not read
    const testutil::TempBam tmp("groups", sam);
    const BamReader bam(tmp.path());
    PipelineParams params;
    params.bam = tmp.path();
    const CellTypeTable cts;
    ReadBuilder builder(params.read, cts);
    Progress progress;

    int built = 0;
    std::vector<std::vector<uint32_t>> ids;
    std::vector<std::string> contigs;
    for_each_group(
        params, bam, progress,
        [&](const bam1_t& aln) {
            ++built;
            return builder.build_exons(aln);
        },
        [&](std::vector<Read>&& group, const ContigInfo& contig) {
            ids.emplace_back();
            for (const Read& r : group) ids.back().push_back(r.idx);
            contigs.push_back(contig.name);
        });
    CHECK(built == 3);
    CHECK(ids == std::vector<std::vector<uint32_t>>({{0, 1}, {2}}));
    CHECK(contigs == std::vector<std::string>({"chrA", "chrA"}));

    // for_each_tint is built on it: same reads, tints numbered in genome order.
    std::vector<std::vector<std::string>> tints;
    std::vector<uint32_t> tids;
    for_each_tint(params, bam, cts, progress, [&](Tint&& tint) {
        tids.push_back(tint.tid);
        tints.emplace_back();
        for (const Read& r : tint.reads) tints.back().push_back(r.name);
    });
    CHECK(tids == std::vector<uint32_t>({0, 1}));
    CHECK(tints == std::vector<std::vector<std::string>>({{"a", "b"}, {"c"}}));
}
