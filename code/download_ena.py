#!/usr/bin/env python3
"""Download paired-end FASTQ files directly from ENA and verify their MD5.

ENA mirrors the SRA runs and serves ready-made ``.fastq.gz`` files, so this
script skips ``prefetch``, ``fasterq-dump`` and recompression. It writes the
same file names as ``prepare_data.py`` (``data/raw/<run>_1.fastq.gz`` and
``_2``), so runs already prepared by either script are reused.

Only Python's standard library is used.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SAMPLE_SHEET = PROJECT_ROOT / "data" / "metadata" / "sample_sheet_template.csv"
DEFAULT_RAW_DIR = PROJECT_ROOT / "data" / "raw"
ENA_FILEREPORT = "https://www.ebi.ac.uk/ena/portal/api/filereport"
ENA_FIELDS = "run_accession,read_count,fastq_ftp,fastq_md5,fastq_bytes"
CHUNK_SIZE = 4 * 1024 * 1024
USER_AGENT = "BioInf-course-ena-downloader/1.0"

_print_lock = threading.Lock()


class DownloadError(Exception):
    """Raised when ENA metadata or a downloaded file is unusable."""


@dataclass(frozen=True)
class RemoteFile:
    run_accession: str
    mate: int
    url: str
    md5: str
    size: int

    @property
    def name(self) -> str:
        return f"{self.run_accession}_{self.mate}.fastq.gz"


def log(message: str) -> None:
    with _print_lock:
        print(message, flush=True)


def human_size(size: float) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if size < 1024 or unit == "TB":
            return f"{size:.1f} {unit}"
        size /= 1024
    return f"{size:.1f} TB"


def load_run_accessions(sample_sheet: Path, only: set[str] | None = None) -> list[str]:
    """Read run accessions of paired-end rows from the sample sheet."""
    try:
        handle = sample_sheet.open("r", encoding="utf-8-sig", newline="")
    except OSError as exc:
        raise DownloadError(f"Cannot read sample sheet {sample_sheet}: {exc}") from exc

    with handle:
        reader = csv.DictReader(handle)
        if "run_accession" not in (reader.fieldnames or []):
            raise DownloadError("Sample sheet is missing the run_accession column.")
        accessions: list[str] = []
        for line_number, row in enumerate(reader, start=2):
            accession = (row.get("run_accession") or "").strip().upper()
            if not accession:
                continue
            layout = (row.get("library_layout") or "PAIRED").strip().upper()
            if layout.replace("-", "").replace(" ", "") not in {"PAIRED", "PAIREDEND", "PE"}:
                raise DownloadError(
                    f"Row {line_number}: {accession} is not paired-end ({layout})."
                )
            if accession in accessions:
                raise DownloadError(f"Duplicate run accession: {accession}.")
            accessions.append(accession)

    if only:
        unknown = only - set(accessions)
        if unknown:
            raise DownloadError(
                "Not in the sample sheet: " + ", ".join(sorted(unknown))
            )
        accessions = [accession for accession in accessions if accession in only]
    if not accessions:
        raise DownloadError(f"No run accessions found in {sample_sheet}.")
    return accessions


def fetch_with_retries(url: str, retries: int, timeout: int = 120) -> bytes:
    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(request, timeout=timeout) as response:
                return response.read()
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            if "CERTIFICATE_VERIFY_FAILED" in str(exc):
                raise DownloadError(
                    "Python cannot verify HTTPS certificates. Point it at the "
                    "system CA bundle, e.g. SSL_CERT_FILE=/etc/ssl/cert.pem "
                    "(macOS) or /etc/ssl/certs/ca-certificates.crt (Linux)."
                ) from exc
            last_error = exc
            wait = min(60, 5 * attempt)
            log(f"  ENA request failed ({exc}); retry {attempt}/{retries} in {wait}s")
            time.sleep(wait)
    raise DownloadError(f"ENA request failed after {retries} attempts: {last_error}")


def parse_filereport(accession: str, report: list[dict[str, str]]) -> list[RemoteFile]:
    """Turn one ENA filereport row into the run's _1 and _2 FASTQ files."""
    rows = [row for row in report if row.get("run_accession") == accession]
    if len(rows) != 1:
        raise DownloadError(f"ENA returned {len(rows)} records for {accession}.")
    row = rows[0]
    urls = [value for value in (row.get("fastq_ftp") or "").split(";") if value]
    md5s = (row.get("fastq_md5") or "").split(";")
    sizes = (row.get("fastq_bytes") or "").split(";")
    if not (len(urls) == len(md5s) == len(sizes)):
        raise DownloadError(f"ENA file lists for {accession} have different lengths.")

    files: list[RemoteFile] = []
    for url, md5, size in zip(urls, md5s, sizes):
        # Some paired runs also carry an unpaired <run>.fastq.gz; keep _1 and _2.
        for mate in (1, 2):
            if url.endswith(f"/{accession}_{mate}.fastq.gz"):
                if not url.startswith(("http://", "https://")):
                    url = "https://" + url
                files.append(RemoteFile(accession, mate, url, md5.lower(), int(size)))
    if sorted(file.mate for file in files) != [1, 2]:
        raise DownloadError(f"ENA does not list both _1 and _2 FASTQ files for {accession}.")
    return sorted(files, key=lambda file: file.mate)


def query_ena(accession: str, retries: int) -> list[RemoteFile]:
    query = urllib.parse.urlencode(
        {
            "accession": accession,
            "result": "read_run",
            "fields": ENA_FIELDS,
            "format": "json",
        }
    )
    body = fetch_with_retries(f"{ENA_FILEREPORT}?{query}", retries)
    try:
        report = json.loads(body)
    except json.JSONDecodeError as exc:
        raise DownloadError(f"ENA returned unreadable metadata for {accession}.") from exc
    return parse_filereport(accession, report)


def file_md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(CHUNK_SIZE), b""):
            digest.update(chunk)
    return digest.hexdigest()


def missing_files(raw_dir: Path, files: list[RemoteFile]) -> list[RemoteFile]:
    """Files of a run not yet in raw_dir.

    A final file name only appears after a complete, verified download (or a
    complete prepare_data.py conversion), so a lone mate is kept and only the
    other one is fetched.
    """
    return [remote for remote in files if not (raw_dir / remote.name).is_file()]


def download_file(remote: RemoteFile, raw_dir: Path, retries: int) -> Path:
    """Download one file with resume support, then check its size and MD5."""
    destination = raw_dir / remote.name
    partial = raw_dir / f"{remote.name}.partial"

    for attempt in range(1, retries + 1):
        offset = partial.stat().st_size if partial.is_file() else 0
        if offset > remote.size:
            partial.unlink()
            offset = 0
        try:
            if offset < remote.size:
                headers = {"User-Agent": USER_AGENT}
                if offset:
                    headers["Range"] = f"bytes={offset}-"
                    log(f"  {remote.name}: resuming at {human_size(offset)}")
                request = urllib.request.Request(remote.url, headers=headers)
                with urllib.request.urlopen(request, timeout=300) as response:
                    if offset and response.status != 206:
                        # The server ignored the range: start again from zero.
                        offset = 0
                    mode = "ab" if offset else "wb"
                    received = offset
                    started = time.monotonic()
                    next_report = 0.0
                    with partial.open(mode) as handle:
                        for chunk in iter(lambda: response.read(CHUNK_SIZE), b""):
                            handle.write(chunk)
                            received += len(chunk)
                            elapsed = time.monotonic() - started
                            if elapsed >= next_report:
                                speed = (received - offset) / elapsed if elapsed else 0
                                log(
                                    f"  {remote.name}: {received / remote.size:5.1%} "
                                    f"({human_size(received)} / {human_size(remote.size)}, "
                                    f"{human_size(speed)}/s)"
                                )
                                next_report = elapsed + 60

            size = partial.stat().st_size
            if size != remote.size:
                raise DownloadError(
                    f"{remote.name}: got {size} bytes, ENA lists {remote.size}."
                )
            checksum = file_md5(partial)
            if checksum != remote.md5:
                partial.unlink()
                raise DownloadError(
                    f"{remote.name}: MD5 {checksum} does not match ENA {remote.md5}."
                )
            os.replace(partial, destination)
            log(f"  {remote.name}: done, MD5 verified")
            return destination
        except (urllib.error.URLError, TimeoutError, OSError, DownloadError) as exc:
            if attempt == retries:
                raise DownloadError(f"{remote.name}: failed after {retries} attempts: {exc}")
            wait = min(120, 10 * attempt)
            log(f"  {remote.name}: {exc}; retry {attempt}/{retries} in {wait}s")
            time.sleep(wait)
    raise DownloadError(f"{remote.name}: download failed.")


def verify_existing(remote: RemoteFile, raw_dir: Path) -> bool:
    return file_md5(raw_dir / remote.name) == remote.md5


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Download paired-end FASTQ files from ENA and verify their MD5."
    )
    parser.add_argument(
        "--sample-sheet",
        type=Path,
        default=DEFAULT_SAMPLE_SHEET,
        help=f"CSV with a run_accession column (default: {DEFAULT_SAMPLE_SHEET})",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=DEFAULT_RAW_DIR,
        help=f"Output folder for FASTQ files (default: {DEFAULT_RAW_DIR})",
    )
    parser.add_argument(
        "--runs",
        nargs="+",
        metavar="RUN",
        help="Only these run accessions (they must be in the sample sheet).",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=4,
        help="Files downloaded at the same time (default: 4).",
    )
    parser.add_argument(
        "--retries",
        type=int,
        default=5,
        help="Attempts per ENA request and per file (default: 5).",
    )
    parser.add_argument(
        "--verify-existing",
        action="store_true",
        help=(
            "Also check MD5 of FASTQ pairs that already exist. Files made by "
            "prepare_data.py were recompressed, so their MD5 never matches ENA; "
            "they are reported, not deleted."
        ),
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Query ENA and list what would be downloaded, without downloading.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.jobs < 1 or args.retries < 1:
        print("ERROR: --jobs and --retries must be at least 1.", file=sys.stderr)
        return 2

    raw_dir = args.raw_dir.resolve()
    try:
        only = {run.upper() for run in args.runs} if args.runs else None
        accessions = load_run_accessions(args.sample_sheet.resolve(), only)
        print(f"{len(accessions)} run(s) in {args.sample_sheet.resolve()}.", flush=True)

        to_download: list[RemoteFile] = []
        mismatched: list[str] = []
        for accession in accessions:
            files = query_ena(accession, args.retries)
            missing = missing_files(raw_dir, files)
            if args.verify_existing:
                for remote in files:
                    if remote not in missing and not verify_existing(remote, raw_dir):
                        mismatched.append(remote.name)
            if not missing:
                print(f"{accession}: already present; skipping.")
                continue
            to_download.extend(missing)
            print(
                f"{accession}: will download {len(missing)} file(s), "
                f"{human_size(sum(file.size for file in missing))}."
            )

        total = sum(file.size for file in to_download)
        print(
            f"\n{len(to_download)} file(s), {human_size(total)} to download "
            f"into {raw_dir}."
        )
        if mismatched:
            print(
                "MD5 differs from ENA (expected for files recompressed by "
                "prepare_data.py): " + ", ".join(mismatched)
            )
        if args.dry_run or not to_download:
            return 0

        raw_dir.mkdir(parents=True, exist_ok=True)
        failures: list[str] = []
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = {
                pool.submit(download_file, remote, raw_dir, args.retries): remote
                for remote in to_download
            }
            for future in as_completed(futures):
                try:
                    future.result()
                except DownloadError as exc:
                    failures.append(str(exc))
                    log(f"ERROR: {exc}")
    except DownloadError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    if failures:
        print(
            f"\n{len(failures)} file(s) failed. Rerun the same command to resume.",
            file=sys.stderr,
        )
        return 1
    print(f"\nAll files downloaded and verified in {raw_dir}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
