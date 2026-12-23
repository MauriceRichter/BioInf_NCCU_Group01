#!/usr/bin/env python3
"""Step 4: align paired FASTQs with HISAT2 and write sorted BAMs and alignment QC."""

from __future__ import annotations

import argparse
import csv
import os
import re
import subprocess
import sys
from pathlib import Path

from alignment_inputs import (PROJECT_ROOT, PipelineError, Run, add_common_arguments,
                              load_runs, require_tools, validated_args)

DEFAULT_RAW_DIR = PROJECT_ROOT / "data" / "raw"
ALIGNMENT_FIELDS = ["run_accession", "species", "library_id", "read_pairs", "overall_alignment_rate"]


def parse_hisat2_summary(text: str) -> dict[str, str]:
    """Read the total pairs and overall rate from `hisat2 --new-summary` output."""
    pairs = re.search(r"Total pairs:\s*(\d+)", text)
    rate = re.search(r"Overall alignment rate:\s*([\d.]+)%", text)
    if not pairs or not rate:
        raise PipelineError("Unrecognised HISAT2 summary (expected --new-summary format)")
    return {"read_pairs": pairs.group(1), "overall_alignment_rate": rate.group(1)}


def index_prefix(reference_dir: Path, species: str) -> Path:
    index_dir = reference_dir / species / "hisat2"
    if not (index_dir / ".complete").exists():
        raise PipelineError(
            f"No HISAT2 index for {species} in {index_dir}. "
            f"Run: pixi run python code/s3_prepare_reference.py --species {species}"
        )
    return index_dir / species


def align_run(run: Run, raw_dir: Path, reference_dir: Path, out_dir: Path, threads: int) -> None:
    bam_dir = out_dir / "bam"
    summary_dir = out_dir / "qc" / "hisat2"
    bam_dir.mkdir(parents=True, exist_ok=True)
    summary_dir.mkdir(parents=True, exist_ok=True)
    bam = bam_dir / f"{run.accession}.bam"
    partial = bam_dir / f"{run.accession}.bam.partial"
    summary = summary_dir / f"{run.accession}.summary.txt"
    log_path = bam_dir / f"{run.accession}.log"

    hisat2 = [
        "hisat2", "-p", str(threads), "--new-summary", "--summary-file", str(summary),
        "--no-unal", "-x", str(index_prefix(reference_dir, run.species)),
        "-1", str(raw_dir / run.fastq_1), "-2", str(raw_dir / run.fastq_2),
    ]
    sort = [
        "samtools", "sort", "-@", str(max(1, threads - 1)), "-O", "bam",
        "-T", str(bam_dir / f"{run.accession}.sorttmp"), "-o", str(partial), "-",
    ]
    with log_path.open("w") as log:
        aligner = subprocess.Popen(hisat2, stdout=subprocess.PIPE, stderr=log)
        sorter = subprocess.Popen(sort, stdin=aligner.stdout, stderr=log)
        aligner.stdout.close()
        sort_code = sorter.wait()
        align_code = aligner.wait()
    if align_code != 0 or sort_code != 0:
        partial.unlink(missing_ok=True)
        raise PipelineError(f"{run.accession}: alignment failed; see {log_path}")
    check = subprocess.run(["samtools", "quickcheck", str(partial)], check=False)
    if check.returncode != 0:
        partial.unlink(missing_ok=True)
        raise PipelineError(f"{run.accession}: samtools quickcheck failed; see {log_path}")
    os.replace(partial, bam)


def write_alignment_summary(out_dir: Path, runs: list[Run]) -> Path:
    path = out_dir / "qc" / "alignment_summary.tsv"
    rows = []
    for run in runs:
        summary = out_dir / "qc" / "hisat2" / f"{run.accession}.summary.txt"
        if not summary.exists():
            continue
        values = parse_hisat2_summary(summary.read_text())
        rows.append({"run_accession": run.accession, "species": run.species,
                     "library_id": run.library_id, **values})
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=ALIGNMENT_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return path


def add_alignment_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--raw-dir", type=Path, default=DEFAULT_RAW_DIR)


def align(args: argparse.Namespace, runs: list[Run]) -> None:
    missing = [str(args.raw_dir / name) for run in runs
               for name in (run.fastq_1, run.fastq_2) if not (args.raw_dir / name).exists()]
    if missing:
        raise PipelineError(f"{len(missing)} FASTQ file(s) missing, e.g. {missing[0]}")
    to_align = [run for run in runs if not (args.out_dir / "bam" / f"{run.accession}.bam").exists()]
    print(f"{len(runs)} run(s); {len(runs) - len(to_align)} already aligned, "
          f"{len(to_align)} to align into {args.out_dir / 'bam'}")
    if args.dry_run:
        for run in to_align:
            print(f"  align {run.accession} ({run.species}, {run.library_id})")
        return
    require_tools(["hisat2", "samtools"])
    for position, run in enumerate(to_align, start=1):
        print(f"[{position}/{len(to_align)}] aligning {run.accession} ({run.species})", flush=True)
        align_run(run, args.raw_dir, args.reference_dir, args.out_dir, args.threads)
    summary = write_alignment_summary(args.out_dir, runs)
    print(f"Alignment summary: {summary}")



def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    add_common_arguments(parser)
    add_alignment_arguments(parser)
    args = validated_args(parser, argv)
    try:
        align(args, load_runs(args.sample_sheet, args.runs))
    except PipelineError as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
