# Data

Keep data provenance and small metadata files in Git. Raw FASTQ files and
generated intermediate data are excluded by `.gitignore` because the
presentation estimates roughly 100 GB of compressed reads.

- `metadata/`: sample sheet and accession/provenance notes.
- `raw/`: downloaded reads; do not commit.
- `reference/`: reference genomes, annotations, and the ortholog table. Record
  source and version; do not commit large reference files without agreement.
- `processed/`: generated data such as alignments and count tables; do not
  commit.
