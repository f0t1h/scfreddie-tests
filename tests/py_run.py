#!/usr/bin/env python
"""Python oracle for `freddie-core run --legacy`: GTF (unsorted, tint order)."""
import argparse

from oracle_common import add_split_args, iter_tints, open_output
from freddie.ilp import IlpParams  # noqa: E402
from freddie.isoforms import IsoformsParams, get_isoforms  # noqa: E402


def main():
    parser = argparse.ArgumentParser()
    add_split_args(parser)
    parser.add_argument("--max-isoform-count", type=int, default=20)
    parser.add_argument("--min-read-support", type=int, default=3)
    parser.add_argument("--ilp-time-limit", type=int, default=300)
    parser.add_argument("--max-correction-len", type=int, default=20)
    parser.add_argument("--max-correction-count", type=int, default=3)
    parser.add_argument("--ilp-solver", default="PULP_CBC_CMD")
    parser.add_argument("--readnames-output", default=None)
    args = parser.parse_args()

    params = IsoformsParams(
        max_isoform_count=args.max_isoform_count,
        min_read_support=args.min_read_support,
        ilp_params=IlpParams(
            timeLimit=args.ilp_time_limit,
            max_correction_len=args.max_correction_len,
            max_correction_count=args.max_correction_count,
            ilp_solver=args.ilp_solver,
        ),
    )
    out = open_output(args.output)
    rn = open(args.readnames_output, "w") if args.readnames_output else None
    for tint in iter_tints(args):
        _, isoforms = get_isoforms(tint, params)
        for iso in isoforms:
            print(iso, file=out)
            if rn is not None:
                for read in iso.reads:
                    print(f"{iso.iid}\t{read.name}", file=rn)


if __name__ == "__main__":
    main()
