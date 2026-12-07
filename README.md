# Bioinformatics Group Project

## Project

This project aims to reproduce and extend the analysis in Shiao et al. (2015),
“Expression Divergence of Chemosensory Genes between *Drosophila sechellia* and
Its Sibling Species and Its Implications for Host Shift”
(*Genome Biology and Evolution* 7:2843–2858).

We will compare antennal gene-expression results from the paper with a
reproducible, updated analysis. Differential expression will be tested with
**DESeq2**, rather than the paper's/initial proposal's NOISeq step.

## Data in the assignment

The presentation identifies these RNA-seq GEO series:

| GEO series | Samples described in the presentation | Runs |
| --- | --- | ---: |
| [GSE67587](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67587) | *D. sechellia*, Taiwan | 6 |
| [GSE67861](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67861) | *D. sechellia*, Japan | 6 |
| [GSE67862](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67862) | *D. simulans*, Japan | 6 |

The presentation estimates about 100 GB of compressed FASTQ files in total.
Confirm the run-to-sample mapping, sex, and biological replicate information
from GEO/SRA metadata before analysis. The *D. melanogaster* antennal series
GSE99545 is mentioned as data used in the paper, but is **not** included in
the current assignment scope.

## Repository layout

```text
data/
  metadata/       Sample sheet and data provenance
  raw/            Downloaded FASTQ files (not committed)
  reference/      Genome, annotation, and ortholog inputs
  processed/      Generated intermediate files (not committed)
analysis/         Analysis scripts and notebooks
docs/             Analysis plan and project documentation
results/
  qc/             Read and mapping quality checks
  counts/         Gene-level count tables
  differential/   DESeq2 results
  figures/        Final plots for reporting
```

See [docs/analysis-plan.md](docs/analysis-plan.md) for the proposed workflow,
comparison scope, and decisions that still need confirmation.

## Reproducibility

- Keep scripts, metadata templates, and documentation in Git.
- Do not commit raw FASTQ files or generated intermediate data; the raw data
  alone is estimated at approximately 100 GB.
- Record software versions, reference/annotation versions, and commands used
  for each analysis.
- Run DESeq2 on unnormalised gene-level counts, not TPM/FPKM values. Keep the
  sample metadata and count-matrix column names in sync.

## Paper

Shiao, M.-S. S. et al. (2015). “Expression Divergence of Chemosensory Genes
between *Drosophila sechellia* and Its Sibling Species and Its Implications
for Host Shift.” *Genome Biology and Evolution* 7, 2843–2858.
