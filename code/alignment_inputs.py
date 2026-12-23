#!/usr/bin/env python3
"""Shared sample sheet and command-line options for alignment and counting."""

from __future__ import annotations

import argparse
import csv
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SAMPLE_SHEET = PROJECT_ROOT / "data" / "metadata" / "sample_sheet_template.csv"
DEFAULT_REFERENCE_DIR = PROJECT_ROOT / "data" / "reference"
DEFAULT_OUT_DIR = PROJECT_ROOT / "data" / "processed" / "pipeline"
SPECIES_CODES = {
    "Drosophila melanogaster": "dmel",
    "Drosophila sechellia": "dsec",
    "Drosophila simulans": "dsim",
}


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


def require_tools(names: Iterable[str]) -> None:
    missing = [name for name in names if shutil.which(name) is None]
    if missing:
        raise PipelineError(
            f"Not found: {', '.join(missing)}. Run inside the pixi environment: "
            "pixi run python code/<script>.py ..."
        )


def add_common_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--sample-sheet", type=Path, default=DEFAULT_SAMPLE_SHEET)
    parser.add_argument("--reference-dir", type=Path, default=DEFAULT_REFERENCE_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--runs", nargs="+", help="only these run accessions")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--dry-run", action="store_true", help="show what would be done")


def validated_args(parser: argparse.ArgumentParser, argv: list[str] | None) -> argparse.Namespace:
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error("--threads must be at least 1")
    return args
