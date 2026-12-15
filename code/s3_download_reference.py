#!/usr/bin/env python3
"""Download the FlyBase reference genomes and annotations used by the paper.

Shiao et al. 2015 used FlyBase D. melanogaster r5.48, D. sechellia r1.3 and
D. simulans r1.3. The instructor's ortholog table uses FlyBase gene IDs from
these releases, so newer releases would not match it.

For each species this downloads the whole-genome FASTA and the GFF annotation
into data/reference/<species>/ and records the source URL, size and MD5 in
data/reference/SOURCES.tsv (small enough to commit). When FlyBase publishes an
md5sum.txt next to a file, the download is checked against it.

FlyBase's old FTP host (ftp.flybase.net) refuses connections, so the files are
taken from the s3ftp.flybase.org mirror.

Usage (from the repository root):
    python3 code/s3_download_reference.py --dry-run
    python3 code/s3_download_reference.py
    python3 code/s3_download_reference.py --species dsec dsim
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import os
import sys
import time
import urllib.error
import urllib.request
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_REFERENCE_DIR = PROJECT_ROOT / "data" / "reference"
FLYBASE_GENOMES = "https://s3ftp.flybase.org/genomes"
USER_AGENT = "BioInf-course-reference-downloader/1.0"
CHUNK_SIZE = 4 * 1024 * 1024
SOURCES_FIELDS = ["species", "kind", "file", "url", "bytes", "md5", "md5_checked", "downloaded_at"]


@dataclass(frozen=True)
class Release:
    species: str      # short name used for folders, e.g. "dsec"
    folder: str       # FlyBase folder below /genomes
    version: str      # e.g. "r1.3"

    def url(self, kind: str) -> str:
        subdir, name = self.remote_name(kind)
        return f"{FLYBASE_GENOMES}/{self.folder}/{subdir}/{name}"

    def remote_name(self, kind: str) -> tuple[str, str]:
        if kind == "fasta":
            return "fasta", f"{self.species}-all-chromosome-{self.version}.fasta.gz"
        if kind == "gff":
            return "gff", f"{self.species}-all-no-analysis-{self.version}.gff.gz"
        raise ValueError(f"Unknown file kind: {kind}")


# The paper's releases. Which D. simulans build to use (r1.3 as in the paper,
# or r1.4 FB2014_03, which matches slightly more ortholog IDs) is still open;
# see AGENTS.md. Change the entry here if the group decides otherwise.
RELEASES = {
    "dmel": Release("dmel", "Drosophila_melanogaster/dmel_r5.48_FB2012_06", "r5.48"),
    "dsec": Release("dsec", "Drosophila_sechellia/dsec_r1.3_FB2014_03", "r1.3"),
    "dsim": Release("dsim", "Drosophila_simulans/dsim_r1.3_FB2011_08", "r1.3"),
}
KINDS = ("fasta", "gff")


class DownloadError(Exception):
    """A file could not be downloaded or failed verification."""


def log(message: str) -> None:
    print(message, flush=True)


def open_url(url: str, timeout: int = 120):
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    return urllib.request.urlopen(request, timeout=timeout)


def fetch_md5_list(url: str) -> dict[str, str]:
    """Return {file name: md5} from a FlyBase md5sum.txt, or {} if there is none."""
    try:
        with open_url(url, timeout=60) as response:
            text = response.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as exc:
        if exc.code in (403, 404):
            return {}
        raise
    return parse_md5_list(text)


def parse_md5_list(text: str) -> dict[str, str]:
    sums = {}
    for line in text.splitlines():
        parts = line.split()
        if len(parts) == 2 and len(parts[0]) == 32:
            sums[Path(parts[1].lstrip("*")).name] = parts[0].lower()
    return sums


def file_md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(CHUNK_SIZE), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download(url: str, destination: Path, retries: int) -> None:
    """Download url to destination via a .partial file, retrying on errors."""
    partial = destination.with_name(destination.name + ".partial")
    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            with open_url(url) as response, partial.open("wb") as handle:
                for chunk in iter(lambda: response.read(CHUNK_SIZE), b""):
                    handle.write(chunk)
            os.replace(partial, destination)
            return
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            if "CERTIFICATE_VERIFY_FAILED" in str(exc):
                raise DownloadError(
                    "Python cannot verify HTTPS certificates. Run inside the pixi "
                    "environment (pixi run python ...) or set SSL_CERT_FILE."
                ) from exc
            last_error = exc
            wait = min(60, 5 * attempt)
            log(f"  download failed ({exc}); retry {attempt}/{retries} in {wait}s")
            time.sleep(wait)
    partial.unlink(missing_ok=True)
    raise DownloadError(f"Could not download {url}: {last_error}")


def fetch_reference_file(
    release: Release, kind: str, reference_dir: Path, retries: int
) -> dict[str, str]:
    """Download one file if it is missing and return its SOURCES.tsv row."""
    subdir, name = release.remote_name(kind)
    url = release.url(kind)
    destination = reference_dir / release.species / name
    destination.parent.mkdir(parents=True, exist_ok=True)

    expected = fetch_md5_list(f"{FLYBASE_GENOMES}/{release.folder}/{subdir}/md5sum.txt").get(name)
    if destination.exists():
        log(f"  exists: {destination.relative_to(reference_dir.parent.parent)}")
    else:
        log(f"  downloading {url}")
        download(url, destination, retries)

    actual = file_md5(destination)
    if expected and actual != expected:
        bad = destination.with_name(destination.name + ".bad")
        os.replace(destination, bad)
        raise DownloadError(
            f"MD5 mismatch for {name}: expected {expected}, got {actual}. "
            f"Moved it to {bad.name}; rerun to download again."
        )
    return {
        "species": release.species,
        "kind": kind,
        "file": f"{release.species}/{name}",
        "url": url,
        "bytes": str(destination.stat().st_size),
        "md5": actual,
        "md5_checked": "yes" if expected else "no (FlyBase lists no md5)",
        "downloaded_at": datetime.fromtimestamp(destination.stat().st_mtime, timezone.utc)
        .strftime("%Y-%m-%d"),
    }


def write_sources(path: Path, rows: list[dict[str, str]]) -> None:
    """Merge rows into SOURCES.tsv, replacing earlier rows for the same file."""
    existing: dict[str, dict[str, str]] = {}
    if path.exists():
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                existing[row["file"]] = row
    for row in rows:
        existing[row["file"]] = row
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SOURCES_FIELDS, delimiter="\t")
        writer.writeheader()
        for key in sorted(existing):
            writer.writerow(existing[key])


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--species", nargs="+", choices=sorted(RELEASES), default=sorted(RELEASES),
        help="species to download (default: all)",
    )
    parser.add_argument("--reference-dir", type=Path, default=DEFAULT_REFERENCE_DIR)
    parser.add_argument("--retries", type=int, default=5)
    parser.add_argument("--dry-run", action="store_true", help="list the files without downloading")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.dry_run:
        for species in args.species:
            for kind in KINDS:
                log(f"{species}\t{kind}\t{RELEASES[species].url(kind)}")
        return 0

    rows = []
    try:
        for species in args.species:
            log(f"{species} ({RELEASES[species].version})")
            for kind in KINDS:
                rows.append(fetch_reference_file(RELEASES[species], kind, args.reference_dir, args.retries))
    except DownloadError as exc:
        log(f"ERROR: {exc}")
        return 1
    finally:
        if rows:
            write_sources(args.reference_dir / "SOURCES.tsv", rows)
    log(f"Done. Sources recorded in {args.reference_dir / 'SOURCES.tsv'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
