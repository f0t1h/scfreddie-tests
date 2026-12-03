#pragma once

// The tints of a BAM as `run` and `putagene` make them (for_each_group, ReadBuilder,
// partition_group), in genome order with tids from 0. The reads carry no molecule tags.
#include <cstdint>
#include <utility>
#include <vector>

#include "bam_reader.hpp"
#include "celltypes.hpp"
#include "pipeline.hpp"
#include "read.hpp"
#include "tint_partition.hpp"

namespace testutil {

inline std::vector<freddie::Tint> tints_of(const freddie::PipelineParams& params, freddie::BamReader& bam,
                                           const freddie::CellTypeTable& cts) {
    freddie::ReadBuilder builder(params.read, cts);
    freddie::Progress progress;
    std::vector<freddie::Tint> out;
    freddie::for_each_group(
        params, bam, progress, [&](const bam1_t& aln) { return builder.build(aln); },
        [&](std::vector<freddie::Read>&& group, const freddie::ContigInfo& contig) {
            const freddie::Partition tints = freddie::partition_group(group);
            for (size_t g = 0; g < tints.size(); ++g) {
                freddie::Tint& tint = out.emplace_back();
                tint.contig = contig.name;
                tint.tid = static_cast<uint32_t>(out.size() - 1);
                for (const uint32_t p : tints[g]) tint.reads.push_back(std::move(group[p]));
            }
        });
    return out;
}

}  // namespace testutil
