#!/usr/bin/env python
"""Python oracle for `freddie-core canonize --legacy`: canonical matrices as JSONL."""
import argparse

from oracle_common import add_split_args, dumps, iter_tints, open_output
from freddie.segment import CanonIntervals  # noqa: E402  (path set by oracle_common)


def main():
    parser = argparse.ArgumentParser()
    add_split_args(parser)
    args = parser.parse_args()
    out = open_output(args.output)
    for tint in iter_tints(args):
        cints = CanonIntervals(tint.reads)
        for i in range(10):
            cints.pop(i)
        matrix = cints.get_matrix()
        print(
            dumps(
                {
                    "tid": tint.tid,
                    "intervals": [[i.start, i.end] for i in cints.intervals],
                    "matrix": [[int(v) for v in row] for row in matrix],
                }
            ),
            file=out,
        )


if __name__ == "__main__":
    main()
