"""Shared plumbing for the Python-oracle scripts.

Runs the original Python freddie and emits the same JSONL / GTF that the C++
`freddie-core --legacy` subcommands emit, so both sides can be compared with plain
`diff`. The Python source tree is taken from $FREDDIE_PY_SRC (the directory that
contains the `freddie` package), defaulting to ../../original-implementation.
"""
import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ORIG = os.environ.get("FREDDIE_PY_SRC") or os.path.normpath(
    os.path.join(HERE, "..", "..", "original-implementation"))
sys.path.insert(0, ORIG)

from freddie.split import FredSplit, FredSplitParams, Tint  # noqa: E402


def add_split_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("-b", "--bam", required=True)
    parser.add_argument("--rname-to-celltypes", default=None)
    parser.add_argument("--contig", action="append", default=None)
    parser.add_argument("--contig-min-len", type=int, default=1_000_000)
    parser.add_argument("--cigar-max-del", type=int, default=20)
    parser.add_argument("--polyA-min-len", type=int, default=10)
    parser.add_argument("--polyA-scores", default="1,-2")
    parser.add_argument("--max-reads", type=int, default=None)
    parser.add_argument("-o", "--output", default="")


def make_split(args) -> FredSplit:
    m, x = map(int, args.polyA_scores.split(","))
    return FredSplit(
        bam_path=args.bam,
        contigs=args.contig,
        params=FredSplitParams(
            cigar_max_del=args.cigar_max_del,
            polyA_m_score=m,
            polyA_x_score=x,
            polyA_min_len=args.polyA_min_len,
            contig_min_len=args.contig_min_len,
        ),
        rname_to_celltypes=args.rname_to_celltypes,
    )


def iter_tints(args):
    """Yield Tints exactly like FredSplit.generate_all_tints (tids in genome order),
    skipping (but still numbering) tints larger than --max-reads."""
    split = make_split(args)
    tid = 0
    read_index = 0
    for contig in split.contigs:
        for reads in split.overlapping_reads(split.sam, contig.name, read_index):
            read_index += len(reads)
            for tint_reads in split.get_tints(reads):
                tint = Tint(contig=contig.name, reads=tint_reads, tid=tid)
                tid += 1
                if args.max_reads is not None and len(tint.reads) > args.max_reads:
                    continue
                yield tint


def dumps(obj) -> str:
    return json.dumps(obj, separators=(",", ":"), ensure_ascii=False)


def open_output(path: str):
    return sys.stdout if path == "" else open(path, "w")
