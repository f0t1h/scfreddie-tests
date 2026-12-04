#!/usr/bin/env bash
# Rebuilds tests/data/fixture.bam(.bai) and fixture.celltypes.tsv, the fixture of test_parity.cpp.
# The source is the simulated 10x data set dev1 (five cell lines C1..C5), barcodes and UMIs found by
# flexiplex, aligned by two-pass minimap2. The fixture holds the alignments that overlap REGION, with
# their tags, and the read name to cell line rows of those reads. The region covers three neighbouring
# multi-isoform tints of 54, 69 and 84 reads and the small tints between them.
# Usage: tests/make_fixture.sh [SOURCE_BAM [SOURCE_TSV]]   (needs samtools)
set -euo pipefail
SOURCE_BAM=${1:-/World/lrsc/freddie-port-v2/sim/run/dev1_10x/main.r10.flexA.2pass.bam}
SOURCE_TSV=${2:-/World/lrsc/freddie-port-v2/sim/run/dev1_10x/rname_to_celltypes.r10.tsv}
REGION=21:45981768-46155581
data=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/data
mkdir -p "$data"
samtools view --no-PG -b -o "$data/fixture.bam" "$SOURCE_BAM" "$REGION"
samtools index "$data/fixture.bam"
samtools view "$data/fixture.bam" | cut -f1 | sort -u |
    awk -F'\t' 'NR==FNR { keep[$1] = 1; next } ($1 in keep)' - "$SOURCE_TSV" | sort > "$data/fixture.celltypes.tsv"
echo "reads: $(samtools view -c "$data/fixture.bam"), cell-line rows: $(wc -l < "$data/fixture.celltypes.tsv")"
