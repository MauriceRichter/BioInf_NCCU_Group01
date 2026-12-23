#!/usr/bin/env python3
"""Step 5: count fragments per gene from Step 4 BAMs or measure strandedness."""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
from pathlib import Path

from alignment_inputs import (PipelineError, Run, add_common_arguments, load_runs,
                              require_tools, validated_args)

STRAND_FIELDS = ["species", "runs", "assigned_s0", "assigned_s1", "assigned_s2",
                 "s1_share", "verdict"]


def parse_featurecounts_assigned(summary_text: str) -> int:
    """Total 'Assigned' fragments over all BAM columns of a .summary file."""
    for line in summary_text.splitlines():
        columns = line.split("\t")
        if columns and columns[0] == "Assigned":
            return sum(int(value) for value in columns[1:])
    raise PipelineError("No 'Assigned' row in the featureCounts summary")


def strand_verdict(s0: int, s1: int, s2: int) -> tuple[str, str]:
    """Decide strandedness from the assigned counts of -s 0, -s 1 and -s 2.

    Unstranded libraries give s1 and s2 close to each other, each about half of
    s0. Stranded libraries give one of them close to s0 and the other near 0.
    Looking only at which value is largest is not enough.
    """
    if s1 + s2 == 0 or s0 == 0:
        return "", "unclear: no assigned fragments"
    share = s1 / (s1 + s2)
    if 0.4 <= share <= 0.6:
        verdict = "unstranded: use --strandedness 0"
    elif share >= 0.9:
        verdict = "stranded (forward): use --strandedness 1"
    elif share <= 0.1:
        verdict = "stranded (reverse): use --strandedness 2"
    else:
        verdict = "unclear: inspect before counting"
    return f"{share:.3f}", verdict


def annotation(reference_dir: Path, species: str) -> Path:
    gtf = reference_dir / species / f"{species}.gtf"
    if not gtf.exists():
        raise PipelineError(f"No {gtf}. Run code/s3_prepare_reference.py first.")
    return gtf


def run_featurecounts(gtf: Path, bams: list[Path], output: Path, strandedness: int,
                      threads: int, log_path: Path) -> None:
    command = [
        "featureCounts", "-p", "--countReadPairs", "-t", "exon", "-g", "gene_id",
        "-s", str(strandedness), "-T", str(threads), "-a", str(gtf), "-o", str(output),
        *map(str, bams),
    ]
    with log_path.open("w") as log:
        completed = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=False)
    if completed.returncode != 0:
        raise PipelineError(f"featureCounts failed; see {log_path}")


def featurecounts_to_matrix(featurecounts_output: Path, matrix: Path, runs: list[Run]) -> int:
    """Rewrite featureCounts output as gene_id, length, one column per run."""
    with featurecounts_output.open() as handle:
        lines = [line.rstrip("\n").split("\t") for line in handle if not line.startswith("#")]
    header, body = lines[0], lines[1:]
    bam_columns = header[6:]
    if len(bam_columns) != len(runs):
        raise PipelineError(f"{featurecounts_output}: expected {len(runs)} BAM columns")
    for column, run in zip(bam_columns, runs):
        if Path(column).name != f"{run.accession}.bam":
            raise PipelineError(f"{featurecounts_output}: column {column} is not {run.accession}")
    partial = matrix.with_name(matrix.name + ".partial")
    with partial.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_id", "length", *(run.accession for run in runs)])
        for columns in body:
            writer.writerow([columns[0], columns[5], *columns[6:]])
    os.replace(partial, matrix)
    return len(body)


def by_species(runs: list[Run]) -> dict[str, list[Run]]:
    groups: dict[str, list[Run]] = {}
    for run in runs:
        groups.setdefault(run.species, []).append(run)
    return groups


def strand_test(runs: list[Run], reference_dir: Path, out_dir: Path, threads: int) -> Path:
    test_dir = out_dir / "qc" / "strandedness"
    test_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for species, group in sorted(by_species(runs).items()):
        bams = [out_dir / "bam" / f"{run.accession}.bam" for run in group]
        assigned = []
        for strandedness in (0, 1, 2):
            output = test_dir / f"{species}.s{strandedness}.txt"
            run_featurecounts(annotation(reference_dir, species), bams, output, strandedness,
                              threads, test_dir / f"{species}.s{strandedness}.log")
            assigned.append(parse_featurecounts_assigned(Path(f"{output}.summary").read_text()))
        share, verdict = strand_verdict(*assigned)
        rows.append({"species": species, "runs": len(group), "assigned_s0": assigned[0],
                     "assigned_s1": assigned[1], "assigned_s2": assigned[2],
                     "s1_share": share, "verdict": verdict})
        print(f"{species}: -s 0 {assigned[0]}, -s 1 {assigned[1]}, -s 2 {assigned[2]} -> {verdict}")
    path = out_dir / "qc" / "strandedness.tsv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=STRAND_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return path


def count(runs: list[Run], reference_dir: Path, out_dir: Path, strandedness: int,
          threads: int) -> None:
    counts_dir = out_dir / "counts"
    counts_dir.mkdir(parents=True, exist_ok=True)
    for species, group in sorted(by_species(runs).items()):
        bams = [out_dir / "bam" / f"{run.accession}.bam" for run in group]
        output = counts_dir / f"{species}.featureCounts.txt"
        run_featurecounts(annotation(reference_dir, species), bams, output, strandedness,
                          threads, counts_dir / f"{species}.featureCounts.log")
        assigned = parse_featurecounts_assigned(Path(f"{output}.summary").read_text())
        genes = featurecounts_to_matrix(output, counts_dir / f"{species}_counts.tsv", group)
        print(f"{species}: {genes} genes x {len(group)} runs, {assigned} fragments assigned "
              f"-> {counts_dir / f'{species}_counts.tsv'}")


def add_count_arguments(parser: argparse.ArgumentParser, *, required: bool) -> None:
    mode = parser.add_mutually_exclusive_group(required=required)
    mode.add_argument("--strandedness", type=int, choices=(0, 1, 2),
                      help="featureCounts -s value; measure it first with --strand-test")
    mode.add_argument("--strand-test", action="store_true",
                      help="count with -s 0, 1 and 2 and report which fits")


def count_aligned_runs(args: argparse.Namespace, runs: list[Run]) -> None:
    bam_dir = args.out_dir / "bam"
    missing = [run.accession for run in runs if not (bam_dir / f"{run.accession}.bam").is_file()]
    if missing:
        raise PipelineError(f"Missing BAM for {missing[0]} in {bam_dir}. Run Step 4 first.")
    if args.dry_run:
        print("featureCounts -s 0, 1, 2 per species" if args.strand_test
              else f"featureCounts -s {args.strandedness} per species")
        return
    require_tools(["featureCounts"])
    if args.strand_test:
        print(f"Strandedness: {strand_test(runs, args.reference_dir, args.out_dir, args.threads)}")
    else:
        count(runs, args.reference_dir, args.out_dir, args.strandedness, args.threads)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    add_common_arguments(parser)
    add_count_arguments(parser, required=True)
    args = validated_args(parser, argv)
    try:
        count_aligned_runs(args, load_runs(args.sample_sheet, args.runs))
    except PipelineError as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
