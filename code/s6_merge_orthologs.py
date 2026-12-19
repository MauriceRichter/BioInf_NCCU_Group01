#!/usr/bin/env python3
"""Merge species-specific featureCounts tables by one-to-one ortholog."""

from __future__ import annotations

import argparse
import csv
import re
import sys
from dataclasses import dataclass
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SAMPLE_SHEET = PROJECT_ROOT / "data" / "metadata" / "sample_sheet_template.csv"
DEFAULT_OUTPUT = PROJECT_ROOT / "results" / "counts" / "ortholog_counts.tsv"
SPECIES = ("Dmel", "Dsec", "Dsim")
SPECIES_ALIASES = {
    "dmel": "Dmel",
    "dmelanogaster": "Dmel",
    "drosophilamelanogaster": "Dmel",
    "dsec": "Dsec",
    "dsechellia": "Dsec",
    "drosophilasechellia": "Dsec",
    "dsim": "Dsim",
    "dsimulans": "Dsim",
    "drosophilasimulans": "Dsim",
}
RUN_ACCESSION_PATTERN = re.compile(r"(?:SRR|ERR|DRR)\d+", re.IGNORECASE)
FEATURECOUNTS_ANNOTATION_COLUMNS = (
    "geneid",
    "chr",
    "start",
    "end",
    "strand",
    "length",
)


class MergeError(Exception):
    """Raised when an input table cannot be safely merged."""


@dataclass(frozen=True)
class Sample:
    run_accession: str
    species: str


@dataclass(frozen=True)
class Ortholog:
    ortholog_id: str
    gene_ids: dict[str, str]


def normalize_species(value: str, source: str) -> str:
    normalized = re.sub(r"[^a-z]", "", value.casefold())
    species = SPECIES_ALIASES.get(normalized)
    if species is None:
        raise MergeError(
            f"{source}: unknown species {value!r}; expected Dmel, Dsec, or Dsim "
            "or a full Drosophila species name."
        )
    return species


def load_samples(sample_sheet: Path) -> list[Sample]:
    try:
        handle = sample_sheet.open("r", encoding="utf-8-sig", newline="")
    except OSError as exc:
        raise MergeError(f"Cannot read sample sheet {sample_sheet}: {exc}") from exc

    with handle:
        reader = csv.DictReader(handle)
        required_columns = {"run_accession", "species"}
        missing_columns = required_columns - set(reader.fieldnames or [])
        if missing_columns:
            missing = ", ".join(sorted(missing_columns))
            raise MergeError(f"Sample sheet is missing required columns: {missing}")

        samples: list[Sample] = []
        seen_accessions: set[str] = set()
        for line_number, row in enumerate(reader, start=2):
            accession = (row.get("run_accession") or "").strip().upper()
            raw_species = (row.get("species") or "").strip()
            if not accession:
                if any((value or "").strip() for value in row.values()):
                    raise MergeError(
                        f"Sample sheet row {line_number} has metadata but no "
                        "run_accession."
                    )
                continue
            if not RUN_ACCESSION_PATTERN.fullmatch(accession):
                raise MergeError(
                    f"Sample sheet row {line_number}: invalid run accession "
                    f"{accession!r}."
                )
            if accession in seen_accessions:
                raise MergeError(f"Duplicate sample-sheet run accession: {accession}.")
            if not raw_species:
                raise MergeError(
                    f"Sample sheet row {line_number}: species is required for "
                    f"{accession}."
                )

            samples.append(
                Sample(
                    accession,
                    normalize_species(raw_species, f"Sample sheet row {line_number}"),
                )
            )
            seen_accessions.add(accession)

    if not samples:
        raise MergeError(f"No samples found in {sample_sheet}.")
    return samples


def read_table_rows(path: Path, delimiter: str) -> tuple[list[str], list[list[str]]]:
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            rows = [
                row
                for row in csv.reader(handle, delimiter=delimiter)
                if row and any(field.strip() for field in row)
            ]
    except OSError as exc:
        raise MergeError(f"Cannot read input table {path}: {exc}") from exc

    while rows and rows[0][0].lstrip().startswith("#"):
        rows.pop(0)
    if not rows:
        raise MergeError(f"Input table is empty: {path}")
    return rows[0], rows[1:]


def accession_from_column(column: str, path: Path) -> str:
    normalized_column = column.replace("\\", "/").rsplit("/", maxsplit=1)[-1]
    match = RUN_ACCESSION_PATTERN.search(normalized_column)
    if match is None:
        raise MergeError(
            f"{path}: cannot identify an SRA run accession in count column "
            f"{column!r}. Expected a column name or BAM filename containing "
            "an SRR/ERR/DRR accession."
        )
    return match.group().upper()


def load_count_table(
    path: Path,
    species: str,
    samples: list[Sample],
) -> dict[str, dict[str, int]]:
    header, rows = read_table_rows(path, "\t")
    normalized_header = [field.strip().casefold() for field in header]
    if normalized_header[0] not in {"geneid", "gene_id", "gene", "id"}:
        raise MergeError(
            f"{path}: first column must contain gene IDs "
            "(Geneid/Gene_ID/Gene/ID)."
        )

    if tuple(normalized_header[:6]) == FEATURECOUNTS_ANNOTATION_COLUMNS:
        sample_column_indices = list(range(6, len(header)))
    elif (
        len(normalized_header) >= 2
        and normalized_header[0] in {"geneid", "gene_id"}
        and normalized_header[1] in {"length", "gene_length"}
    ):
        sample_column_indices = list(range(2, len(header)))
    else:
        sample_column_indices = list(range(1, len(header)))
    if not sample_column_indices:
        raise MergeError(f"{path}: no sample count columns found.")

    sample_species = {sample.run_accession: sample.species for sample in samples}
    run_accessions: list[str] = []
    seen_columns: set[str] = set()
    for column_index in sample_column_indices:
        if column_index >= len(header) or not header[column_index].strip():
            raise MergeError(f"{path}: empty or missing sample column in header.")
        accession = accession_from_column(header[column_index].strip(), path)
        if accession not in sample_species:
            raise MergeError(
                f"{path}: count column {header[column_index]!r} maps to {accession}, "
                "which is absent from the sample sheet."
            )
        if sample_species[accession] != species:
            raise MergeError(
                f"{path}: {accession} is marked as {sample_species[accession]} in "
                f"the sample sheet, not {species}."
            )
        if accession in seen_columns:
            raise MergeError(f"{path}: duplicate count column for {accession}.")
        seen_columns.add(accession)
        run_accessions.append(accession)

    expected_accessions = {
        sample.run_accession for sample in samples if sample.species == species
    }
    if not expected_accessions:
        raise MergeError(
            f"The sample sheet has no {species} samples, but a {species} count "
            "table was provided."
        )
    if seen_columns != expected_accessions:
        missing = sorted(expected_accessions - seen_columns)
        unexpected = sorted(seen_columns - expected_accessions)
        details = []
        if missing:
            details.append(f"missing count columns for {', '.join(missing)}")
        if unexpected:
            details.append(f"unexpected columns for {', '.join(unexpected)}")
        raise MergeError(f"{path}: sample columns do not match the sample sheet: "
                         f"{'; '.join(details)}.")

    counts: dict[str, dict[str, int]] = {}
    for line_number, row in enumerate(rows, start=2):
        if row[0].lstrip().startswith("#"):
            continue
        if len(row) != len(header):
            raise MergeError(
                f"{path} row {line_number}: expected {len(header)} fields, "
                f"found {len(row)}."
            )
        gene_id = row[0].strip()
        if not gene_id:
            raise MergeError(f"{path} row {line_number}: gene ID is empty.")
        if gene_id in counts:
            raise MergeError(f"{path}: duplicate gene ID {gene_id!r}.")

        sample_counts: dict[str, int] = {}
        for column_index, accession in zip(sample_column_indices, run_accessions):
            value = row[column_index].strip()
            try:
                count = int(value)
            except ValueError as exc:
                raise MergeError(
                    f"{path} row {line_number}: count for {accession} is not "
                    f"an integer: {value!r}."
                ) from exc
            if count < 0:
                raise MergeError(
                    f"{path} row {line_number}: count for {accession} is negative."
                )
            sample_counts[accession] = count
        counts[gene_id] = sample_counts
    return counts


def load_gene_lengths(path: Path) -> dict[str, int] | None:
    """Return gene lengths in bp, or None if the table has no length column."""
    header, rows = read_table_rows(path, "\t")
    normalized_header = [field.strip().casefold() for field in header]
    if tuple(normalized_header[:6]) == FEATURECOUNTS_ANNOTATION_COLUMNS:
        length_index = 5
    elif len(normalized_header) >= 2 and normalized_header[1] in {
        "length",
        "gene_length",
    }:
        length_index = 1
    else:
        return None

    lengths: dict[str, int] = {}
    for row in rows:
        if row[0].lstrip().startswith("#"):
            continue
        gene_id = row[0].strip()
        value = row[length_index].strip()
        if not value.isdecimal() or int(value) == 0:
            raise MergeError(
                f"{path}: length of {gene_id} is not a positive integer: {value!r}."
            )
        lengths[gene_id] = int(value)
    return lengths


def read_orthologs(path: Path) -> list[Ortholog]:
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            sample = handle.read(4096)
            handle.seek(0)
            try:
                dialect = csv.Sniffer().sniff(sample, delimiters=",\t")
            except csv.Error:
                dialect = csv.excel
            reader = csv.DictReader(handle, dialect=dialect)
            fieldnames = reader.fieldnames or []
            columns = {
                re.sub(r"[^a-z]", "", name.strip().lstrip("#").casefold()): name
                for name in fieldnames
            }
            required_columns = {"gene", "dmel", "dsec", "dsim"}
            missing_columns = required_columns - columns.keys()
            if missing_columns:
                missing = ", ".join(sorted(missing_columns))
                raise MergeError(
                    f"{path}: ortholog table is missing required columns: {missing}. "
                    "Expected #gene,Dmel,Dsec,Dsim."
                )

            orthologs: list[Ortholog] = []
            seen_ortholog_ids: set[str] = set()
            seen_species_ids = {species: set() for species in SPECIES}
            for line_number, row in enumerate(reader, start=2):
                ortholog_id = (row.get(columns["gene"]) or "").strip()
                if not ortholog_id:
                    if any((value or "").strip() for value in row.values()):
                        raise MergeError(
                            f"{path} row {line_number}: ortholog ID (#gene) is empty."
                        )
                    continue
                if ortholog_id in seen_ortholog_ids:
                    raise MergeError(
                        f"{path}: duplicate ortholog ID {ortholog_id!r}."
                    )
                gene_ids = {
                    species: (row.get(columns[species.casefold()]) or "").strip()
                    for species in SPECIES
                }
                for species, gene_id in gene_ids.items():
                    if not gene_id:
                        continue
                    if gene_id in seen_species_ids[species]:
                        raise MergeError(
                            f"{path}: {species} gene ID {gene_id!r} appears in "
                            "more than one ortholog."
                        )
                    seen_species_ids[species].add(gene_id)
                orthologs.append(Ortholog(ortholog_id, gene_ids))
                seen_ortholog_ids.add(ortholog_id)
    except OSError as exc:
        raise MergeError(f"Cannot read ortholog table {path}: {exc}") from exc

    if not orthologs:
        raise MergeError(f"No ortholog rows found in {path}.")
    return orthologs


def write_tsv(path: Path, header: list[str], rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)
    except OSError as exc:
        raise MergeError(f"Cannot write output {path}: {exc}") from exc


def lengths_path_for(output: Path) -> Path:
    return output.with_name(f"{output.stem}_lengths.tsv")


def merge_ortholog_counts(
    count_tables: dict[str, Path],
    ortholog_table: Path,
    sample_sheet: Path,
    output: Path,
) -> tuple[int, int, Path]:
    samples = load_samples(sample_sheet)
    required_species = {"Dsec", "Dsim"}
    if not required_species.issubset(count_tables):
        raise MergeError("Count tables for both Dsec and Dsim are required.")
    unknown_species = set(count_tables) - set(SPECIES)
    if unknown_species:
        raise MergeError(
            f"Unsupported count table species: {', '.join(sorted(unknown_species))}."
        )
    sample_species = {sample.species for sample in samples}
    missing_required_samples = sorted(required_species - sample_species)
    if missing_required_samples:
        raise MergeError(
            "The sample sheet has no samples for required species: "
            f"{', '.join(missing_required_samples)}."
        )
    missing_sample_rows = sorted(set(count_tables) - sample_species)
    if missing_sample_rows:
        raise MergeError(
            "No sample-sheet rows for count table species: "
            f"{', '.join(missing_sample_rows)}."
        )

    counts_by_species = {
        species: load_count_table(count_tables[species], species, samples)
        for species in SPECIES
        if species in count_tables
    }
    lengths_by_species = {
        species: load_gene_lengths(count_tables[species])
        for species in counts_by_species
    }
    orthologs = read_orthologs(ortholog_table)

    output_samples = [sample for sample in samples if sample.species in count_tables]
    output_rows: list[list[str]] = []
    kept_orthologs: list[Ortholog] = []
    excluded_rows: list[list[str]] = []
    for ortholog in orthologs:
        missing: list[str] = []
        for species in SPECIES:
            if species not in count_tables:
                continue
            gene_id = ortholog.gene_ids[species]
            if not gene_id:
                missing.append(f"{species}:missing_gene_id")
            elif gene_id not in counts_by_species[species]:
                missing.append(f"{species}:gene_id_not_found_in_counts")

        if missing:
            excluded_rows.append(
                [ortholog.ortholog_id, ",".join(missing)]
            )
            continue

        row = [ortholog.ortholog_id]
        for sample in output_samples:
            gene_id = ortholog.gene_ids[sample.species]
            row.append(str(counts_by_species[sample.species][gene_id][sample.run_accession]))
        output_rows.append(row)
        kept_orthologs.append(ortholog)

    write_tsv(
        output,
        ["ortholog_id", *(sample.run_accession for sample in output_samples)],
        output_rows,
    )
    excluded_path = output.with_name(f"{output.stem}_excluded.tsv")
    write_tsv(excluded_path, ["ortholog_id", "reason"], excluded_rows)

    # The same ortholog can have a different annotated length in each species,
    # so Step 7 needs one length per species to compare species fairly.
    lengths_path = lengths_path_for(output)
    if all(lengths is not None for lengths in lengths_by_species.values()):
        write_tsv(
            lengths_path,
            ["ortholog_id", *lengths_by_species],
            [
                [
                    ortholog.ortholog_id,
                    *(
                        str(lengths[ortholog.gene_ids[species]])
                        for species, lengths in lengths_by_species.items()
                    ),
                ]
                for ortholog in kept_orthologs
            ],
        )
    else:
        # Do not leave lengths from an earlier run beside the new counts.
        lengths_path.unlink(missing_ok=True)
    return len(output_rows), len(excluded_rows), excluded_path


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Merge Dsec and Dsim counts into a raw ortholog-by-sample matrix; "
            "Dmel counts are optional."
        )
    )
    parser.add_argument("--dmel-counts", type=Path)
    parser.add_argument("--dsec-counts", type=Path, required=True)
    parser.add_argument("--dsim-counts", type=Path, required=True)
    parser.add_argument("--orthologs", type=Path, required=True)
    parser.add_argument(
        "--sample-sheet", type=Path, default=DEFAULT_SAMPLE_SHEET
    )
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    count_tables = {"Dsec": args.dsec_counts, "Dsim": args.dsim_counts}
    if args.dmel_counts is not None:
        count_tables["Dmel"] = args.dmel_counts
    try:
        merged_count, excluded_count, excluded_path = merge_ortholog_counts(
            count_tables,
            args.orthologs,
            args.sample_sheet,
            args.output,
        )
    except MergeError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    print(f"Wrote {merged_count} complete orthologs to {args.output}.")
    print(f"Excluded {excluded_count} incomplete orthologs; see {excluded_path}.")
    lengths_path = lengths_path_for(args.output)
    if lengths_path.exists():
        print(f"Wrote gene lengths per species to {lengths_path}.")
    else:
        print("No gene lengths written: a count table has no length column.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
