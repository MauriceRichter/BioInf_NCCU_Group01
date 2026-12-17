#!/usr/bin/env python3
"""Download SRA runs, convert paired-end reads, and run FastQC.

SRA archives are fetched with prefetch by default; ``--source aws`` downloads
them with curl from NCBI's public AWS mirror instead (prefetch is then the
fallback). FASTQ files are compressed with pigz when it is installed.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SAMPLE_SHEET = PROJECT_ROOT / "data" / "metadata" / "sample_sheet_template.csv"
DEFAULT_WORK_DIR = PROJECT_ROOT / "data" / "processed" / "fasterq_tmp"
SUPPORTED_SERIES = {"GSE67587", "GSE67861", "GSE67862", "GSE99545"}
RUN_ACCESSION_PATTERN = re.compile(r"^(?:SRR|ERR|DRR)\d+$")
REQUIRED_TOOLS = ("prefetch", "fasterq-dump", "fastqc")
AWS_SRA_URL = "https://sra-pub-run-odp.s3.amazonaws.com/sra/{accession}/{accession}"
SOURCES = ("aws", "prefetch")


class PreparationError(Exception):
    """Raised when an input or a generated data-preparation file is invalid."""


@dataclass(frozen=True)
class Sample:
    run_accession: str
    geo_series: str


def load_samples(sample_sheet: Path) -> list[Sample]:
    """Read and validate the run accessions needed for data preparation."""
    try:
        handle = sample_sheet.open("r", encoding="utf-8-sig", newline="")
    except OSError as exc:
        raise PreparationError(f"Cannot read sample sheet {sample_sheet}: {exc}") from exc

    with handle:
        reader = csv.DictReader(handle)
        required_columns = {"run_accession", "geo_series", "library_layout"}
        available_columns = set(reader.fieldnames or [])
        missing_columns = required_columns - available_columns
        if missing_columns:
            missing = ", ".join(sorted(missing_columns))
            raise PreparationError(f"Sample sheet is missing required columns: {missing}")

        samples: list[Sample] = []
        seen_accessions: set[str] = set()
        for line_number, row in enumerate(reader, start=2):
            accession = (row.get("run_accession") or "").strip().upper()
            series = (row.get("geo_series") or "").strip().upper()
            layout = (row.get("library_layout") or "").strip().upper()

            if not accession:
                if any((value or "").strip() for value in row.values()):
                    raise PreparationError(
                        f"Row {line_number} contains sample metadata but no run_accession."
                    )
                continue

            if not RUN_ACCESSION_PATTERN.fullmatch(accession):
                raise PreparationError(
                    f"Row {line_number}: invalid SRA run accession {accession!r}."
                )
            if accession in seen_accessions:
                raise PreparationError(f"Duplicate run accession: {accession}.")
            if series not in SUPPORTED_SERIES:
                raise PreparationError(
                    f"Row {line_number}: geo_series must be one of "
                    f"{', '.join(sorted(SUPPORTED_SERIES))}."
                )
            normalized_layout = layout.replace("-", "").replace(" ", "")
            if normalized_layout not in {"PAIRED", "PAIREDEND", "PE"}:
                raise PreparationError(
                    f"Row {line_number}: expected paired-end library_layout "
                    "(PAIRED, PAIRED-END, or PE), as specified in the presentation."
                )

            seen_accessions.add(accession)
            samples.append(Sample(accession, series))

    if not samples:
        raise PreparationError(
            f"No run accessions found in {sample_sheet}. Fill in run_accession, "
            "geo_series, and library_layout before starting."
        )
    return samples


def run_command(command: list[str]) -> None:
    """Run a command, showing it and forwarding its output to the terminal."""
    print(f"\n$ {shlex.join(command)}", flush=True)
    subprocess.run(command, check=True)


def expected_fastqs(raw_dir: Path, accession: str) -> tuple[Path, Path]:
    return (
        raw_dir / f"{accession}_1.fastq.gz",
        raw_dir / f"{accession}_2.fastq.gz",
    )


def existing_fastq_pair(raw_dir: Path, accession: str) -> tuple[Path, Path] | None:
    fastq_1, fastq_2 = expected_fastqs(raw_dir, accession)
    present = (fastq_1.is_file(), fastq_2.is_file())
    if present == (False, False):
        return None
    if present != (True, True):
        raise PreparationError(
            f"Incomplete FASTQ pair for {accession} in {raw_dir}. "
            "Remove the incomplete run files and rerun."
        )
    if fastq_1.stat().st_size == 0 or fastq_2.stat().st_size == 0:
        raise PreparationError(f"FASTQ files for {accession} must not be empty.")
    return fastq_1, fastq_2


def download_from_aws(accession: str, archive: Path) -> bool:
    """Fetch the .sra archive from NCBI's public AWS mirror with curl.

    Returns False (after removing nothing that could be resumed) when curl is
    missing or the download fails, so the caller can fall back to prefetch.
    """
    if shutil.which("curl") is None:
        print("curl not found; using prefetch instead.")
        return False
    partial = archive.with_name(f"{archive.name}.partial")
    try:
        run_command(
            [
                "curl",
                "--fail",
                "--location",
                "--retry",
                "5",
                "--retry-delay",
                "10",
                "--continue-at",
                "-",
                "--output",
                str(partial),
                AWS_SRA_URL.format(accession=accession),
            ]
        )
    except subprocess.CalledProcessError as exc:
        print(
            f"AWS download of {accession} failed (curl exit {exc.returncode}); "
            "falling back to prefetch. A partial file is kept for the next try."
        )
        return False
    if not partial.is_file() or partial.stat().st_size == 0:
        partial.unlink(missing_ok=True)
        print(f"AWS returned an empty archive for {accession}; falling back to prefetch.")
        return False
    os.replace(partial, archive)
    return True


def ensure_sra_archive(sample: Sample, sra_dir: Path, source: str = "prefetch") -> Path:
    run_dir = sra_dir / sample.run_accession
    archive = run_dir / f"{sample.run_accession}.sra"
    if archive.is_file() and archive.stat().st_size > 0:
        return archive

    run_dir.mkdir(parents=True, exist_ok=True)
    if source == "aws" and download_from_aws(sample.run_accession, archive):
        return archive
    run_command(
        [
            "prefetch",
            sample.run_accession,
            "-O",
            str(run_dir),
            "--max-size",
            "u",
        ]
    )
    nested = run_dir / sample.run_accession / archive.name
    if not archive.is_file() and nested.is_file():
        # Some prefetch versions write <out>/<run>/<run>.sra even when -O
        # already names the run's folder; move it up to the expected place.
        os.replace(nested, archive)
        for leftover in nested.parent.iterdir():
            leftover.unlink()
        nested.parent.rmdir()
    if not archive.is_file() or archive.stat().st_size == 0:
        raise PreparationError(
            f"prefetch completed but the expected archive was not created: {archive}"
        )
    return archive


def compress_fastq(source: Path, destination: Path, threads: int = 1) -> Path:
    partial = destination.with_name(f"{destination.name}.partial")
    partial.unlink(missing_ok=True)
    pigz = shutil.which("pigz")
    if pigz is not None:
        command = [pigz, "-6", "--processes", str(threads), "--stdout", str(source)]
        print(f"\n$ {shlex.join(command)} > {shlex.quote(str(partial))}", flush=True)
        try:
            with partial.open("wb") as output_file:
                subprocess.run(command, stdout=output_file, check=True)
        except (OSError, subprocess.CalledProcessError) as exc:
            partial.unlink(missing_ok=True)
            raise PreparationError(f"pigz could not compress {source}: {exc}") from exc
        if partial.stat().st_size == 0:
            partial.unlink(missing_ok=True)
            raise PreparationError(f"Compression produced an empty file: {partial}")
        return partial

    try:
        with source.open("rb") as input_file, gzip.open(
            partial, "wb", compresslevel=6
        ) as output_file:
            shutil.copyfileobj(input_file, output_file, length=1024 * 1024)
        if partial.stat().st_size == 0:
            raise PreparationError(f"Compression produced an empty file: {partial}")
    except (OSError, EOFError) as exc:
        partial.unlink(missing_ok=True)
        raise PreparationError(f"Could not compress {source}: {exc}") from exc
    return partial


def convert_to_fastq(
    sample: Sample,
    archive: Path,
    raw_dir: Path,
    work_dir: Path,
    threads: int,
) -> tuple[Path, Path]:
    raw_dir.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(
        prefix=f"{sample.run_accession}-", dir=work_dir
    ) as temporary_directory:
        temporary_root = Path(temporary_directory)
        output_dir = temporary_root / "output"
        scratch_dir = temporary_root / "scratch"
        output_dir.mkdir()
        scratch_dir.mkdir()

        run_command(
            [
                "fasterq-dump",
                str(archive),
                "--split-files",
                "--threads",
                str(threads),
                "--outdir",
                str(output_dir),
                "--temp",
                str(scratch_dir),
            ]
        )

        uncompressed_fastqs = (
            output_dir / f"{sample.run_accession}_1.fastq",
            output_dir / f"{sample.run_accession}_2.fastq",
        )
        for fastq in uncompressed_fastqs:
            if not fastq.is_file() or fastq.stat().st_size == 0:
                raise PreparationError(
                    "fasterq-dump did not create both expected paired-end files "
                    f"for {sample.run_accession}."
                )

        destinations = expected_fastqs(raw_dir, sample.run_accession)
        partials = [
            compress_fastq(source, destination, threads)
            for source, destination in zip(uncompressed_fastqs, destinations)
        ]
        committed: list[Path] = []
        try:
            for partial, destination in zip(partials, destinations):
                os.replace(partial, destination)
                committed.append(destination)
        except OSError as exc:
            for path in committed:
                path.unlink(missing_ok=True)
            for path in partials:
                path.unlink(missing_ok=True)
            raise PreparationError(
                f"Could not finalize compressed FASTQ files for "
                f"{sample.run_accession}: {exc}"
            ) from exc

    return destinations


def has_fastqc_reports(qc_dir: Path, accession: str) -> bool:
    return all(
        any(qc_dir.glob(f"{accession}_{read}*fastqc.html"))
        for read in (1, 2)
    )


def run_fastqc(
    sample: Sample,
    fastqs: tuple[Path, Path],
    qc_dir: Path,
    threads: int,
) -> None:
    qc_dir.mkdir(parents=True, exist_ok=True)
    if has_fastqc_reports(qc_dir, sample.run_accession):
        print(f"FastQC reports already exist for {sample.run_accession}; skipping.")
        return

    run_command(
        [
            "fastqc",
            "--threads",
            str(threads),
            "--outdir",
            str(qc_dir),
            *(str(path) for path in fastqs),
        ]
    )
    if not has_fastqc_reports(qc_dir, sample.run_accession):
        raise PreparationError(
            f"FastQC completed but paired reports were not found for "
            f"{sample.run_accession} in {qc_dir}."
        )


def process_sample(
    sample: Sample,
    sra_dir: Path,
    raw_dir: Path,
    work_dir: Path,
    qc_dir: Path,
    threads: int,
    source: str = "prefetch",
) -> None:
    fastqs = existing_fastq_pair(raw_dir, sample.run_accession)
    if fastqs is None:
        archive = ensure_sra_archive(sample, sra_dir, source)
        fastqs = convert_to_fastq(sample, archive, raw_dir, work_dir, threads)
    else:
        print(f"Paired FASTQ files already exist for {sample.run_accession}; skipping download.")
    run_fastqc(sample, fastqs, qc_dir, threads)


def print_dry_run(
    samples: list[Sample],
    sra_dir: Path,
    raw_dir: Path,
    qc_dir: Path,
    threads: int,
    source: str = "prefetch",
) -> None:
    compressor = "pigz" if shutil.which("pigz") else "Python gzip (install pigz to speed this up)"
    for sample in samples:
        accession = sample.run_accession
        fastqs = existing_fastq_pair(raw_dir, accession)
        if fastqs is None:
            archive = sra_dir / accession / f"{accession}.sra"
            if not archive.is_file():
                if source == "aws":
                    print(
                        f"\nWould download {AWS_SRA_URL.format(accession=accession)} "
                        f"with curl to {archive} (prefetch if that fails)"
                    )
                else:
                    print(
                        f"\nWould run: prefetch {accession} -O "
                        f"{sra_dir / accession} --max-size u"
                    )
            print(
                f"Would convert {archive} with fasterq-dump --split-files "
                f"(--threads {threads}) and compress the paired FASTQ files with {compressor}."
            )
            fastqs = expected_fastqs(raw_dir, accession)
        if not has_fastqc_reports(qc_dir, accession):
            print(
                f"Would run FastQC (--threads {threads}) on "
                f"{fastqs[0]} and {fastqs[1]}."
            )
        else:
            print(f"FastQC reports already exist for {accession}; would skip.")


def available_tools() -> list[str]:
    return [tool for tool in REQUIRED_TOOLS if shutil.which(tool) is None]


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Download SRA run accessions, convert paired-end reads to gzipped "
            "FASTQ, and run FastQC."
        )
    )
    parser.add_argument(
        "--sample-sheet",
        type=Path,
        default=DEFAULT_SAMPLE_SHEET,
        help=f"CSV with run_accession, geo_series, and library_layout "
        f"(default: {DEFAULT_SAMPLE_SHEET})",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=4,
        help="Threads for fasterq-dump, pigz and FastQC (default: 4).",
    )
    parser.add_argument(
        "--source",
        choices=SOURCES,
        default="prefetch",
        help="Where to get .sra archives: prefetch (default), or NCBI's AWS "
        "mirror via curl with prefetch as the fallback (aws).",
    )
    parser.add_argument(
        "--work-dir",
        type=Path,
        default=DEFAULT_WORK_DIR,
        help="Scratch folder for fasterq-dump's temporary and uncompressed "
        "files, about 30-40 GB per run while it is converted (default: "
        f"{DEFAULT_WORK_DIR}). A local disk such as /tmp/fasterq is much faster "
        "than network storage; the final .fastq.gz files still go to data/raw/.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate the sample sheet and print planned commands without running them.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.threads < 1:
        print("ERROR: --threads must be at least 1.", file=sys.stderr)
        return 2

    try:
        samples = load_samples(args.sample_sheet.resolve())
        sra_dir = PROJECT_ROOT / "data" / "sra"
        raw_dir = PROJECT_ROOT / "data" / "raw"
        work_dir = args.work_dir.resolve()
        qc_dir = PROJECT_ROOT / "results" / "qc" / "fastqc"

        print(f"Temporary conversion files go to {work_dir}.")
        print(
            f"Validated {len(samples)} paired-end run(s) from "
            f"{args.sample_sheet.resolve()}."
        )
        if args.dry_run:
            print_dry_run(samples, sra_dir, raw_dir, qc_dir, args.threads, args.source)
            return 0

        missing_tools = available_tools()
        if missing_tools:
            raise PreparationError(
                "Required command-line tools were not found on PATH: "
                f"{', '.join(missing_tools)}. Install SRA Toolkit and FastQC first."
            )

        for index, sample in enumerate(samples, start=1):
            print(f"\n[{index}/{len(samples)}] {sample.run_accession} ({sample.geo_series})")
            process_sample(
                sample,
                sra_dir,
                raw_dir,
                work_dir,
                qc_dir,
                args.threads,
                args.source,
            )
    except (PreparationError, OSError, subprocess.CalledProcessError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    print("\nData preparation completed. FASTQ files are in data/raw/.")
    print("FastQC reports are in results/qc/fastqc/.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
