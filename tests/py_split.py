#!/usr/bin/env python
"""Python oracle for `freddie-core split --legacy`: tints as JSONL."""
import argparse

from oracle_common import add_split_args, dumps, iter_tints, open_output


def main():
    parser = argparse.ArgumentParser()
    add_split_args(parser)
    args = parser.parse_args()
    out = open_output(args.output)
    for tint in iter_tints(args):
        reads = []
        for r in tint.reads:
            reads.append(
                {
                    "idx": r.idx,
                    "name": r.name,
                    "strand": r.strand,
                    "qlen": r.qlen,
                    "intervals": [[i.query.start, i.query.end, i.target.start, i.target.end] for i in r.intervals],
                    "polyAs": [[p.overhang, p.length, p.slack] for p in r.polyAs],
                    "cell_types": sorted(r.cell_types),
                }
            )
        print(dumps({"contig": tint.contig, "tid": tint.tid, "reads": reads}), file=out)


if __name__ == "__main__":
    main()
