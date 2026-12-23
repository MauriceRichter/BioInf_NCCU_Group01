#!/usr/bin/env python3
"""Compatibility command for Step 4 alignment followed by optional Step 5 counting."""

from __future__ import annotations

import argparse
import sys

from alignment_inputs import PipelineError, add_common_arguments, load_runs, validated_args
from s4_align import add_alignment_arguments, align
from s5_count import add_count_arguments, count_aligned_runs


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    add_common_arguments(parser)
    add_alignment_arguments(parser)
    add_count_arguments(parser, required=False)
    return validated_args(parser, argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        runs = load_runs(args.sample_sheet, args.runs)
        align(args, runs)
        if args.dry_run:
            if args.strand_test:
                print("  then featureCounts with -s 0, 1, 2 per species")
            elif args.strandedness is not None:
                print(f"  then featureCounts -s {args.strandedness} per species")
        elif args.strand_test or args.strandedness is not None:
            count_aligned_runs(args, runs)
        else:
            print("Alignment complete. Run Step 5 with --strand-test or --strandedness.")
    except PipelineError as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
