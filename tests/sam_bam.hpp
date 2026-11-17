// Test helpers: alignment records and small indexed BAM files made from SAM text.
#pragma once

#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <unistd.h>

#include <htslib/kstring.h>
#include <htslib/sam.h>

namespace testutil {

// One alignment parsed from a SAM line, against a header with the contigs chrA (5 Mb) and chrS (1 kb).
class Record {
public:
    explicit Record(const std::string& line) {
        static const char* kHeader = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrA\tLN:5000000\n@SQ\tSN:chrS\tLN:1000\n";
        hdr_ = sam_hdr_parse(std::char_traits<char>::length(kHeader), kHeader);
        rec_ = bam_init1();
        kstring_t ks = {0, 0, nullptr};
        kputs(line.c_str(), &ks);
        const int r = sam_parse1(&ks, hdr_, rec_);
        free(ks.s);
        if (r < 0) {
            bam_destroy1(rec_);
            sam_hdr_destroy(hdr_);
            throw std::runtime_error("cannot parse SAM line: " + line);
        }
    }
    ~Record() {
        bam_destroy1(rec_);
        sam_hdr_destroy(hdr_);
    }
    Record(const Record&) = delete;
    Record& operator=(const Record&) = delete;
    [[nodiscard]] const bam1_t& get() const { return *rec_; }

private:
    sam_hdr_t* hdr_ = nullptr;
    bam1_t* rec_ = nullptr;
};

// An indexed BAM written from SAM text (header and coordinate-sorted records) in its own
// temporary directory, removed with the object.
class TempBam {
public:
    TempBam(const std::string& name, const std::string& sam_text) {
        dir_ = std::filesystem::temp_directory_path() / ("freddie_test_" + std::to_string(::getpid()) + "_" + name);
        std::filesystem::create_directories(dir_);
        const std::filesystem::path sam = dir_ / "reads.sam";
        { std::ofstream(sam) << sam_text; }
        bam_ = dir_ / "reads.bam";
        samFile* in = sam_open(sam.c_str(), "r");
        sam_hdr_t* hdr = in != nullptr ? sam_hdr_read(in) : nullptr;
        samFile* out = sam_open(bam_.c_str(), "wb");
        bool ok = in != nullptr && hdr != nullptr && out != nullptr && sam_hdr_write(out, hdr) == 0;
        bam1_t* rec = bam_init1();
        int r = 0;
        while (ok && (r = sam_read1(in, hdr, rec)) >= 0) {
            ok = sam_write1(out, hdr, rec) >= 0;
        }
        ok = ok && r == -1;
        bam_destroy1(rec);
        if (hdr != nullptr) sam_hdr_destroy(hdr);
        if (in != nullptr) sam_close(in);
        if (out != nullptr) ok = sam_close(out) == 0 && ok;
        ok = ok && sam_index_build(bam_.c_str(), 0) == 0;
        if (!ok) {
            std::filesystem::remove_all(dir_);
            throw std::runtime_error("cannot write test BAM " + name);
        }
    }
    ~TempBam() { std::filesystem::remove_all(dir_); }
    TempBam(const TempBam&) = delete;
    TempBam& operator=(const TempBam&) = delete;
    [[nodiscard]] const std::filesystem::path& path() const { return bam_; }
    [[nodiscard]] const std::filesystem::path& dir() const { return dir_; }

private:
    std::filesystem::path dir_;
    std::filesystem::path bam_;
};

}  // namespace testutil
