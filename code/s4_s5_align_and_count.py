#!/usr/bin/env python3
"""Align each run to its own species and count reads per gene (pipeline steps 4-5).

Input:
    data/metadata/sample_sheet_template.csv  runs, species, library_id, FASTQ names
    <raw-dir>/<run>_1.fastq.gz, _2.fastq.gz   reads (data/raw or data/test/raw)
    data/reference/<species>/                 written by s3_prepare_reference.py

Output, all under --out-dir (one folder per data set, so the Mac test data and
the full AUP data never mix):
    bam/<run>.bam                      HISAT2 alignments, coordinate-sorted
    qc/hisat2/<run>.summary.txt        HISAT2 alignment summary per run
    qc/alignment_summary.tsv           one row per run: read pairs, alignment rate
    qc/strandedness.tsv                with --strand-test
    counts/<species>.featureCounts.txt raw featureCounts output (+ .summary)
    counts/<species>_counts.tsv        gene_id, length, one column per run

Each run is counted separately: lanes of the same library are not merged here,
because NOISeq and DESeq2 treat lanes differently (see docs/pipeline-plan.md).

Typical use (from the repository root):
    # 1. align, then measure the library strandedness on the aligned runs
    pixi run python code/s4_s5_align_and_count.py --raw-dir data/test/raw \
        --out-dir data/test/pipeline --strand-test
    # 2. count with the strandedness the test reported (0, 1 or 2)
    pixi run python code/s4_s5_align_and_count.py --raw-dir data/test/raw \
        --out-dir data/test/pipeline --strandedness 0

Rerunning skips runs whose BAM already exists. A BAM is written under a
temporary name and renamed only after `samtools quickcheck` passes, so an
interrupted run never leaves a truncated BAM under the final name.
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SAMPLE_SHEET = PROJECT_ROOT / "data" / "metadata" / "sample_sheet_template.csv"
DEFAULT_RAW_DIR = PROJECT_ROOT / "data" / "raw"
DEFAULT_REFERENCE_DIR = PROJECT_ROOT / "data" / "reference"
DEFAULT_OUT_DIR = PROJECT_ROOT / "data" / "processed" / "pipeline"
SPECIES_CODES = {
    "Drosophila melanogaster": "dmel",
    "Drosophila sechellia": "dsec",
    "Drosophila simulans": "dsim",
}
ALIGNMENT_FIELDS = ["run_accession", "species", "library_id", "read_pairs", "overall_alignment_rate"]
STRAND_FIELDS = ["species", "runs", "assigned_s0", "assigned_s1", "assigned_s2",
                 "s1_share", "verdict"]


class PipelineError(RuntimeError):
    """A problem the user must fix; reported without a traceback."""


@dataclass(frozen=True)
class Run:
    accession: str
    species: str        # short code: dmel, dsec or dsim
    library_id: str
    fastq_1: str
    fastq_2: str


def load_runs(sample_sheet: Path, only: Iterable[str] | None = None) -> list[Run]:
    with sample_sheet.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    runs = []
    for row in rows:
        species_name = row["species"].strip()
        if species_name not in SPECIES_CODES:
            raise PipelineError(f"{row['run_accession']}: unknown species {species_name!r}")
        runs.append(Run(
            accession=row["run_accession"].strip(),
            species=SPECIES_CODES[species_name],
            library_id=row["library_id"].strip(),
            fastq_1=row["fastq_1"].strip(),
            fastq_2=row["fastq_2"].strip(),
        ))
    if only:
        wanted = list(dict.fromkeys(only))
        known = {run.accession for run in runs}
        unknown = [accession for accession in wanted if accession not in known]
        if unknown:
            raise PipelineError(f"Runs not in the sample sheet: {', '.join(unknown)}")
        runs = [run for run in runs if run.accession in set(wanted)]
    return runs


def parse_hisat2_summary(text: str) -> dict[str, str]:
    """Read the total pairs and overall rate from `hisat2 --new-summary` output."""
    pairs = re.search(r"Total pairs:\s*(\d+)", text)
    rate = re.search(r"Overall alignment rate:\s*([\d.]+)%", text)
    if not pairs or not rate:
        raise PipelineError("Unrecognised HISAT2 summary (expected --new-summary format)")
    return {"read_pairs": pairs.group(1), "overall_alignment_rate": rate.group(1)}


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


def require_tools(names: Iterable[str]) -> None:
    missing = [name for name in names if shutil.which(name) is None]
    if missing:
        raise PipelineError(
            f"Not found: {', '.join(missing)}. Run inside the pixi environment: "
            "pixi run python code/s4_s5_align_and_count.py ..."
        )


def index_prefix(reference_dir: Path, species: str) -> Path:
    index_dir = reference_dir / species / "hisat2"
    if not (index_dir / ".complete").exists():
        raise PipelineError(
            f"No HISAT2 index for {species} in {index_dir}. "
            f"Run: pixi run python code/s3_prepare_reference.py --species {species}"
        )
    return index_dir / species


def annotation(reference_dir: Path, species: str) -> Path:
    gtf = reference_dir / species / f"{species}.gtf"
    if not gtf.exists():
        raise PipelineError(f"No {gtf}. Run code/s3_prepare_reference.py first.")
    return gtf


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


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--sample-sheet", type=Path, default=DEFAULT_SAMPLE_SHEET)
    parser.add_argument("--raw-dir", type=Path, default=DEFAULT_RAW_DIR)
    parser.add_argument("--reference-dir", type=Path, default=DEFAULT_REFERENCE_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--runs", nargs="+", help="only these run accessions")
    parser.add_argument("--threads", type=int, default=4)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--strandedness", type=int, choices=(0, 1, 2),
                      help="featureCounts -s value; measure it first with --strand-test")
    mode.add_argument("--strand-test", action="store_true",
                      help="count with -s 0, 1 and 2 and report which fits")
    parser.add_argument("--dry-run", action="store_true", help="show what would be done")
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error("--threads must be at least 1")
    return args


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        runs = load_runs(args.sample_sheet, args.runs)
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
            if args.strand_test:
                print("  then featureCounts with -s 0, 1, 2 per species")
            elif args.strandedness is not None:
                print(f"  then featureCounts -s {args.strandedness} per species")
            return 0

        require_tools(["hisat2", "samtools", "featureCounts"])
        for position, run in enumerate(to_align, start=1):
            print(f"[{position}/{len(to_align)}] aligning {run.accession} ({run.species})", flush=True)
            align_run(run, args.raw_dir, args.reference_dir, args.out_dir, args.threads)
        summary = write_alignment_summary(args.out_dir, runs)
        print(f"Alignment summary: {summary}")

        if args.strand_test:
            print(f"Strandedness: {strand_test(runs, args.reference_dir, args.out_dir, args.threads)}")
        elif args.strandedness is not None:
            count(runs, args.reference_dir, args.out_dir, args.strandedness, args.threads)
        else:
            print("Not counted: run again with --strand-test, then with --strandedness 0, 1 or 2.")
    except PipelineError as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
