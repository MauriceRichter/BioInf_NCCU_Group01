# Expression Divergence of Chemosensory Genes between *Drosophila sechellia* and Its Sibling Species and Its Implications for Host Shift

### Members

* Maurice Richter, StudentID: 115509807
* 顧韻宜, StudentID: 115753133 
* 葛洪亮, StudentID: 114753136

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

The Step 6 and 7 scripts are available in step order: [Step 6,
ortholog-count merging](code/s6_merge_orthologs.py), and [Step 7, differential
expression](code/s7_differential_expression.R). Their inputs, assumptions,
and run commands are documented in the [code guide](code/README.md) and
[pipeline plan](docs/pipeline-plan.en.md). The server run completed with
10,022 complete orthologs and 13 excluded incomplete orthologs; Step 7 and
Step 8 outputs are tracked. The four family heatmaps need regeneration with
the corrected gene-symbol matching rule described in the final report.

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
`data/metadata/`; raw FASTQ, reference indexes, and large alignment
intermediates are excluded from Git. Curated QC reports, count summaries,
differential-expression tables, and figures under `results/` are tracked.

### `code/`

Analysis stages and packages are documented in
[code/README.md](code/README.md). The workflow uses both NOISeq and DESeq2 for
the selected project comparisons, followed by interpretation and heatmap
scripts for Step 8.

### `results/`

See the [final project report](FINAL_README.md) for the completed workflow,
the confirmed results available from the server run, and a careful comparison
with Shiao et al. (2015). The paper's values are benchmarks, not expected or
guaranteed outcomes for our different contrasts.

## References

- Shiao, M.-S. S. et al. (2015). “Expression Divergence of Chemosensory Genes
  between *Drosophila sechellia* and Its Sibling Species and Its Implications
  for Host Shift.” *Genome Biology and Evolution* 7, 2843–2858.
- Noble, W. S. (2009). “A Quick Guide to Organizing Computational Biology
  Projects.” *PLoS Computational Biology* 5(7): e1000424.
  https://doi.org/10.1371/journal.pcbi.1000424
