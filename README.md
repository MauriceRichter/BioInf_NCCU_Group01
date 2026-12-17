# Expression Divergence of Chemosensory Genes between *Drosophila sechellia* and Its Sibling Species and Its Implications for Host Shift

### Members

* Maurice Richter, StudentID: 115509807
* 顧韻宜, StudentID: 115753133 
* 葛洪亮, StudnetID: 114753136 

### Demo

The sample sheet `data/metadata/sample_sheet_template.csv` is populated with
20 paired-end SRA runs: the 18 assignment runs plus two *D. melanogaster*
outgroup runs. On a server with SRA Toolkit
and FastQC installed, run from the repository root:

```sh
python3 code/s1_s2_prepare_data.py --dry-run
python3 code/s1_s2_prepare_data.py --threads 4
```

The download is estimated at about 120 GB of compressed FASTQ data, in addition to SRA
archives and temporary extraction space. Check the server's available storage
before starting; see [the server instructions](code/README.md).

The Step 6 and 7 scripts are prepared in step order: [Step 6,
ortholog-count merging](code/s6_merge_orthologs.py), and [Step 7, differential
expression](code/s7_differential_expression.R). Their inputs, assumptions,
and run commands are documented in the [code guide](code/README.md) and
[pipeline plan](docs/pipeline-plan.en.md); they have not yet been run on the
full count tables.

## Folder organization and project information

This repository follows the course final-project template.

### `docs/`

Add the project presentation (PPTX/PDF) and other project documents here.
See [the analysis plan](docs/analysis-plan.md) for the current scope and
workflow outline.

### `data/` — do not upload FASTQ files

The presentation identifies these GEO series:

| Source | Samples described in the presentation | Format | Approx. compressed size |
| --- | --- | --- | ---: |
| [GSE67587](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67587) | *D. sechellia*, Taiwan; 6 runs | Paired-end FASTQ, 2 × 100 bp | 33.6 GB |
| [GSE67861](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67861) | *D. sechellia*, Japan; 6 runs | Paired-end FASTQ, 2 × 100 bp | ~35 GB |
| [GSE67862](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67862) | *D. simulans*, Japan; 6 runs | Paired-end FASTQ, 2 × 100 bp | ~35 GB |
| [GSE99545](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE99545) | *D. melanogaster*, Taiwan; 2 runs | Paired-end FASTQ | not yet measured |
| **Total** | **20 runs** |  | **~120 GB (estimate)** |

The sample sheet contains all 20 run accessions and their run-to-sample, sex,
and replicate mapping. Dmel is included in the data, but the selected Step 7
comparisons use Dsec and Dsim only. Keep metadata and provenance in
`data/metadata/`; raw FASTQ and generated intermediate files are excluded from
Git.

### `code/`

Analysis stages and packages are documented in
[code/README.md](code/README.md). The Step 6 and 7 scripts are prepared, using
both NOISeq and DESeq2 for the selected project comparisons. They have not yet
been run on the full count tables.

### `results/`

The project will reproduce the paper's antennal gene-expression comparisons
as far as the assignment data allow, then compare them with the updated
analysis. The paper reports 231 differing genes and enrichment of
chemosensory genes; these are benchmarks, not expected or guaranteed results.
See [results/README.md](results/README.md) for the planned result sections.

## References

- Shiao, M.-S. S. et al. (2015). “Expression Divergence of Chemosensory Genes
  between *Drosophila sechellia* and Its Sibling Species and Its Implications
  for Host Shift.” *Genome Biology and Evolution* 7, 2843–2858.
- Noble, W. S. (2009). “A Quick Guide to Organizing Computational Biology
  Projects.” *PLoS Computational Biology* 5(7): e1000424.
  https://doi.org/10.1371/journal.pcbi.1000424
