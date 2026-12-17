#!/usr/bin/env python3
"""Make a small test copy of the RNA-seq reads for developing the pipeline.

For each run in the sample sheet this asks NCBI SRA for only the first N read
pairs (default 100,000) with `fastq-dump -X`, so the whole test set is a few
hundred MB instead of ~120 GB. It has the same runs, lanes and file names as
the real data in data/raw/, so every pipeline step can be tried on it first
with --raw-dir data/test/raw.

The first reads of a run are not a random sample, which is fine for testing
that the steps run but not for drawing biological conclusions.

Needs `fastq-dump` from SRA Toolkit; run it inside the pixi environment.

Usage (from the repository root):
    pixi run python code/make_test_data.py --dry-run
    pixi run python code/make_test_data.py
    pixi run python code/make_test_data.py --reads 20000 --runs SRR1952772 SRR1973492
"""

from __future__ import annotations

import argparse
import gzip
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Lock

sys.path.insert(0, str(Path(__file__).resolve().parent))
from s1_s2_prepare_data import (  # noqa: E402  (shared sample-sheet handling)
    DEFAULT_SAMPLE_SHEET,
    PROJECT_ROOT,
    PreparationError,
    expected_fastqs,
    load_samples,
)

DEFAULT_OUT_DIR = PROJECT_ROOT / "data" / "test" / "raw"
DEFAULT_READS = 100_000
FASTQ_DUMP = "fastq-dump"
# Network problems show up as a failed fastq-dump or a truncated file; retry them.
RETRYABLE_ERRORS = (subprocess.CalledProcessError, subprocess.TimeoutExpired, OSError, EOFError)

_print_lock = Lock()


def log(message: str) -> None:
    with _print_lock:
        print(message, flush=True)


def read_id(header: bytes) -> bytes:
    """Return the read name shared by both mates, e.g. b'@SRR1.1' for b'@SRR1.1/1 x'."""
    name = header.split()[0]
    if name.endswith((b"/1", b"/2")):
        name = name[:-2]
    return name


def check_pair(path1: Path, path2: Path) -> int:
    """Check that two gzipped FASTQ files hold the same reads in order; return the count."""
    count = 0
    with gzip.open(path1, "rb") as mate1, gzip.open(path2, "rb") as mate2:
        while True:
            record1 = [mate1.readline() for _ in range(4)]
            record2 = [mate2.readline() for _ in range(4)]
            if not record1[0] and not record2[0]:
                return count
            count += 1
            for record, path in ((record1, path1), (record2, path2)):
                if not record[3] or not record[0].startswith(b"@") or not record[2].startswith(b"+"):
                    raise PreparationError(f"{path.name}: malformed or missing FASTQ record {count}.")
            if read_id(record1[0]) != read_id(record2[0]):
                raise PreparationError(
                    f"{path1.name}: read {count} is not paired "
                    f"({read_id(record1[0]).decode()} vs {read_id(record2[0]).decode()})."
                )


def dump_run(accession: str, out_dir: Path, count: int, timeout: int) -> int:
    """Write the first count read pairs of a run to out_dir; return the pairs kept.

    fastq-dump writes into a temporary folder; the files are moved into place
    only after both mates are complete and paired.
    """
    work = out_dir / f".tmp_{accession}"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    try:
        subprocess.run(
            [FASTQ_DUMP, "-X", str(count), "--split-files", "--gzip", "--outdir", str(work), accession],
            check=True, capture_output=True, text=True, timeout=timeout,
        )
        temp1, temp2 = expected_fastqs(work, accession)
        if not (temp1.is_file() and temp2.is_file()):
            raise PreparationError(f"{accession}: fastq-dump did not write both mates.")
        kept = check_pair(temp1, temp2)
        if kept == 0:
            raise PreparationError(f"{accession}: fastq-dump returned no reads.")
        for temp, final in zip((temp1, temp2), expected_fastqs(out_dir, accession)):
            os.replace(temp, final)
        return kept
    finally:
        shutil.rmtree(work, ignore_errors=True)


def make_run(accession: str, out_dir: Path, count: int, retries: int, timeout: int, wait: float = 10) -> int:
    """Run dump_run, retrying network errors; return the read pairs kept."""
    for attempt in range(1, retries + 1):
        try:
            return dump_run(accession, out_dir, count, timeout)
        except RETRYABLE_ERRORS as exc:
            detail = (getattr(exc, "stderr", None) or str(exc)).strip().splitlines()
            reason = detail[-1] if detail else type(exc).__name__
            if attempt == retries:
                raise PreparationError(f"{reason} (gave up after {retries} attempts)") from exc
            delay = min(60, wait * attempt)
            log(f"  {accession}: {reason}; retry {attempt}/{retries - 1} in {delay:.0f}s")
            time.sleep(delay)
    raise AssertionError("unreachable")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--sample-sheet", type=Path, default=DEFAULT_SAMPLE_SHEET)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--runs", nargs="+", help="only these run accessions (default: all)")
    parser.add_argument("--reads", type=int, default=DEFAULT_READS, help="read pairs per run")
    parser.add_argument("--jobs", type=int, default=4, help="runs downloaded at the same time")
    parser.add_argument("--retries", type=int, default=5, help="attempts per run when a download fails")
    parser.add_argument("--timeout", type=int, default=1800, help="seconds before one attempt is abandoned")
    parser.add_argument("--force", action="store_true", help="remake runs that already exist")
    parser.add_argument("--dry-run", action="store_true", help="list the runs without downloading")
    args = parser.parse_args(argv)
    for name in ("reads", "jobs", "retries", "timeout"):
        if getattr(args, name) < 1:
            parser.error(f"--{name} must be at least 1")
    return args


def select_runs(sample_sheet: Path, only: list[str] | None) -> list[str]:
    runs = [sample.run_accession for sample in load_samples(sample_sheet)]
    if only:
        wanted = {run.upper() for run in only}
        unknown = wanted - set(runs)
        if unknown:
            raise PreparationError("Not in the sample sheet: " + ", ".join(sorted(unknown)))
        runs = [run for run in runs if run in wanted]
    return runs


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        runs = select_runs(args.sample_sheet, args.runs)
    except PreparationError as exc:
        log(f"ERROR: {exc}")
        return 2

    log(f"{len(runs)} run(s), first {args.reads:,} read pairs each from NCBI SRA -> {args.out_dir}")
    if args.dry_run:
        for run in runs:
            log(f"  {run}")
        return 0
    if shutil.which(FASTQ_DUMP) is None:
        log(f"ERROR: {FASTQ_DUMP} not found. Run inside the pixi environment: "
            "pixi run python code/make_test_data.py")
        return 2

    args.out_dir.mkdir(parents=True, exist_ok=True)
    todo = []
    for run in runs:
        if not args.force and all(path.is_file() for path in expected_fastqs(args.out_dir, run)):
            log(f"{run}: exists, skipped")
        else:
            todo.append(run)

    failures = []

    def work(run: str) -> None:
        try:
            kept = make_run(run, args.out_dir, args.reads, args.retries, args.timeout)
        except PreparationError as exc:
            log(f"{run}: FAILED: {exc}")
            failures.append(run)
            return
        note = "" if kept == args.reads else f" (the run only has {kept:,})"
        log(f"{run}: {kept:,} read pairs{note}")

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(work, todo))

    if failures:
        log(f"{len(failures)} run(s) failed: {' '.join(sorted(failures))}. Rerun to retry them.")
        return 1
    log("Done.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
