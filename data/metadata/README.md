# Sample metadata

Use `sample_sheet_template.csv` as the input for the data-preparation script.
It is populated with all 18 SRA runs: six runs (three male and three female
biological replicates) from each of the three GEO series. The run/GSM mappings
and sample descriptions were cross-checked against GEO series metadata and the
ENA run records linked to their BioProjects.

Each row represents one SRA **run**. The preparation script expects paired-end
reads (`PAIRED` or `PAIRED-END`). The `fastq_1` and `fastq_2` fields are the
expected output filenames.

The sheet includes all three replicates of each sex from each series. Do not
infer replicate labels from file names alone.

Sources:

- [GSE67587 (D. sechellia, Taiwan)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67587);
  SRA BioProject [PRJNA280377](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA280377).
- [GSE67861 (D. sechellia, Japan)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67861);
  SRA BioProject [PRJNA281082](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA281082).
- [GSE67862 (D. simulans, Japan)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67862);
  SRA BioProject [PRJNA281084](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA281084).
