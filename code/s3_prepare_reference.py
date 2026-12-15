#!/usr/bin/env python3
"""Prepare the FlyBase references for alignment and counting (pipeline step 3).

Input: the files written by s3_download_reference.py, one folder per species:
    data/reference/<species>/<species>-all-chromosome-<version>.fasta.gz
    data/reference/<species>/<species>-all-no-analysis-<version>.gff.gz

Output in the same folder:
    <species>.gtf          exon lines with gene_id (FBgn) and transcript_id (FBtr)
    <species>.fa           uncompressed genome FASTA
    hisat2/<species>.*.ht2 HISAT2 index
and one row per species in data/reference/ANNOTATION_SUMMARY.tsv.

Why our own GFF-to-GTF conversion instead of gffread: in the old FlyBase GFF
files a transcript's exon lines often come before the transcript line that
names its gene. gffread then writes the transcript ID (FBtr) as gene_id for
about 4,800 D. sechellia transcripts, which would split or lose genes in the
counts. Here the transcript-to-gene links are collected first, so every exon
gets its FBgn gene_id. An exon shared by several transcripts
(Parent=FBtr1,FBtr2) is written once per transcript; featureCounts merges
them when it counts per gene.

Usage (from the repository root, inside the pixi environment):
    pixi run python code/s3_prepare_reference.py --dry-run
    pixi run python code/s3_prepare_reference.py --threads 8
    pixi run python code/s3_prepare_reference.py --species dsec
"""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import shutil
import subprocess
import sys
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, TextIO

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_REFERENCE_DIR = PROJECT_ROOT / "data" / "reference"
SPECIES = ("dmel", "dsec", "dsim")
SUMMARY_NAME = "ANNOTATION_SUMMARY.tsv"
SUMMARY_FIELDS = [
    "species", "fasta", "gff", "sequences", "genes", "transcripts", "exon_lines",
    "transcript_types", "skipped_exons", "seqids_missing_from_fasta",
]


class PrepareError(RuntimeError):
    """A problem the user must fix; reported without a traceback."""


@dataclass
class ConversionResult:
    exon_lines: int = 0
    genes: set[str] = field(default_factory=set)
    transcripts: set[str] = field(default_factory=set)
    transcript_types: Counter = field(default_factory=Counter)
    skipped_exons: int = 0
    seqids: set[str] = field(default_factory=set)


def parse_attributes(text: str) -> dict[str, str]:
    """Parse GFF3 column 9 (key=value;key=value)."""
    attributes = {}
    for item in text.strip().split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            attributes[key.strip()] = value.strip()
    return attributes


def gff_feature_lines(lines: Iterable[str]) -> Iterable[list[str]]:
    """Yield the 9 columns of each feature line, stopping at an embedded FASTA."""
    for line in lines:
        if line.startswith("##FASTA"):
            return
        if not line.strip() or line.startswith("#"):
            continue
        columns = line.rstrip("\n").split("\t")
        if len(columns) == 9:
            yield columns


def convert_gff_to_gtf(gff_lines: Iterable[str], out: TextIO) -> ConversionResult:
    """Write exon lines in GTF format, linking each exon to its FBgn gene."""
    transcript_gene: dict[str, str] = {}
    transcript_type: dict[str, str] = {}
    exons: list[list[str]] = []

    for columns in gff_feature_lines(gff_lines):
        feature_type = columns[2]
        attributes = parse_attributes(columns[8])
        if feature_type == "exon":
            exons.append(columns)
            continue
        feature_id = attributes.get("ID", "")
        parents = attributes.get("Parent", "").split(",")
        genes = [parent for parent in parents if parent.startswith("FBgn")]
        if feature_id.startswith("FBtr") and len(genes) == 1:
            transcript_gene[feature_id] = genes[0]
            transcript_type[feature_id] = feature_type

    result = ConversionResult()
    for columns in exons:
        seqid, source, _, start, end, score, strand, frame, attribute_text = columns
        parents = parse_attributes(attribute_text).get("Parent", "")
        for transcript in filter(None, parents.split(",")):
            gene = transcript_gene.get(transcript)
            if gene is None:
                result.skipped_exons += 1
                continue
            out.write(
                f"{seqid}\t{source}\texon\t{start}\t{end}\t{score}\t{strand}\t{frame}\t"
                f'gene_id "{gene}"; transcript_id "{transcript}";\n'
            )
            result.exon_lines += 1
            result.genes.add(gene)
            result.seqids.add(seqid)
            if transcript not in result.transcripts:
                result.transcripts.add(transcript)
                result.transcript_types[transcript_type[transcript]] += 1
    return result


def find_input(folder: Path, pattern: str) -> Path:
    matches = sorted(folder.glob(pattern))
    if len(matches) != 1:
        raise PrepareError(
            f"Expected exactly one {pattern} in {folder}, found {len(matches)}. "
            "Run code/s3_download_reference.py first."
        )
    return matches[0]


def fasta_names(fasta_path: Path) -> list[str]:
    names = []
    with fasta_path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                names.append(line[1:].split()[0])
    return names


def gunzip_to(source: Path, target: Path) -> None:
    partial = target.with_name(target.name + ".partial")
    with gzip.open(source, "rb") as reader, partial.open("wb") as writer:
        shutil.copyfileobj(reader, writer, length=4 * 1024 * 1024)
    os.replace(partial, target)


def require_tool(name: str) -> None:
    if shutil.which(name) is None:
        raise PrepareError(
            f"{name} not found. Run this script inside the pixi environment: "
            f"pixi run python code/s3_prepare_reference.py"
        )


def index_complete(index_dir: Path, species: str) -> bool:
    return (index_dir / ".complete").exists() and any(index_dir.glob(f"{species}.*.ht2"))


def build_index(fasta: Path, index_dir: Path, species: str, threads: int) -> None:
    partial_dir = index_dir.with_name(index_dir.name + ".partial")
    if partial_dir.exists():
        shutil.rmtree(partial_dir)
    partial_dir.mkdir(parents=True)
    log_path = partial_dir / "hisat2-build.log"
    with log_path.open("w") as log:
        completed = subprocess.run(
            ["hisat2-build", "-p", str(threads), str(fasta), str(partial_dir / species)],
            stdout=log, stderr=subprocess.STDOUT, check=False,
        )
    if completed.returncode != 0:
        raise PrepareError(f"hisat2-build failed for {species}; see {log_path}")
    (partial_dir / ".complete").write_text("ok\n")
    if index_dir.exists():
        shutil.rmtree(index_dir)
    os.replace(partial_dir, index_dir)


def prepare_species(reference_dir: Path, species: str, threads: int, force: bool,
                    dry_run: bool) -> dict[str, str] | None:
    folder = reference_dir / species
    gff = find_input(folder, f"{species}-all-no-analysis-*.gff.gz")
    fasta_gz = find_input(folder, f"{species}-all-chromosome-*.fasta.gz")
    gtf = folder / f"{species}.gtf"
    fasta = folder / f"{species}.fa"
    index_dir = folder / "hisat2"

    steps = []
    if force or not gtf.exists():
        steps.append(f"convert {gff.name} -> {gtf.name}")
    if force or not fasta.exists():
        steps.append(f"decompress {fasta_gz.name} -> {fasta.name}")
    if force or not index_complete(index_dir, species):
        steps.append(f"hisat2-build -> {index_dir.relative_to(reference_dir)}/{species}.*.ht2")
    print(f"{species}: " + ("; ".join(steps) if steps else "already prepared, checking only"))
    if dry_run:
        return None

    if force or not fasta.exists():
        gunzip_to(fasta_gz, fasta)

    partial_gtf = gtf.with_name(gtf.name + ".partial")
    target = partial_gtf if (force or not gtf.exists()) else Path(os.devnull)
    with gzip.open(gff, "rt") as gff_lines, target.open("w") as out:
        result = convert_gff_to_gtf(gff_lines, out)
    if target == partial_gtf:
        os.replace(partial_gtf, gtf)

    names = set(fasta_names(fasta))
    missing = sorted(result.seqids - names)
    if missing:
        raise PrepareError(
            f"{species}: {len(missing)} GTF sequence names are not in the FASTA "
            f"(e.g. {missing[:3]}); counts on them would be zero."
        )
    if not result.genes:
        raise PrepareError(f"{species}: no exons were linked to an FBgn gene.")

    if force or not index_complete(index_dir, species):
        print(f"{species}: building HISAT2 index with {threads} threads (takes a while)...")
        build_index(fasta, index_dir, species, threads)

    types = ",".join(f"{name}:{count}" for name, count in sorted(result.transcript_types.items()))
    print(
        f"{species}: {len(result.genes)} genes, {len(result.transcripts)} transcripts, "
        f"{result.skipped_exons} exon links without a gene, all {len(result.seqids)} "
        "annotated sequences present in the FASTA"
    )
    return {
        "species": species,
        "fasta": fasta_gz.name,
        "gff": gff.name,
        "sequences": str(len(names)),
        "genes": str(len(result.genes)),
        "transcripts": str(len(result.transcripts)),
        "exon_lines": str(result.exon_lines),
        "transcript_types": types,
        "skipped_exons": str(result.skipped_exons),
        "seqids_missing_from_fasta": str(len(missing)),
    }


def write_summary(path: Path, rows: list[dict[str, str]]) -> None:
    existing = {}
    if path.exists():
        with path.open(newline="") as handle:
            existing = {row["species"]: row for row in csv.DictReader(handle, delimiter="\t")}
    for row in rows:
        existing[row["species"]] = row
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SUMMARY_FIELDS, delimiter="\t")
        writer.writeheader()
        for species in sorted(existing):
            writer.writerow(existing[species])


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--reference-dir", type=Path, default=DEFAULT_REFERENCE_DIR)
    parser.add_argument("--species", nargs="+", choices=SPECIES, default=list(SPECIES))
    parser.add_argument("--threads", type=int, default=4, help="threads for hisat2-build")
    parser.add_argument("--force", action="store_true", help="redo every output")
    parser.add_argument("--dry-run", action="store_true", help="show what would be done")
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error("--threads must be at least 1")
    return args


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        if not args.dry_run:
            require_tool("hisat2-build")
        rows = []
        for species in args.species:
            row = prepare_species(args.reference_dir, species, args.threads, args.force, args.dry_run)
            if row:
                rows.append(row)
        if rows:
            write_summary(args.reference_dir / SUMMARY_NAME, rows)
            print(f"Summary written to {args.reference_dir / SUMMARY_NAME}")
    except PrepareError as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
