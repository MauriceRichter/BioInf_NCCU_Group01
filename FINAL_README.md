# Final project report

## Project question

This project processes antennal RNA-seq data for *Drosophila sechellia* and
its relatives, then compares gene-expression patterns with Shiao et al.
(2015), “Expression Divergence of Chemosensory Genes between *Drosophila
sechellia* and Its Sibling Species and Its Implications for Host Shift”
(*Genome Biology and Evolution* 7:2843–2858,
[doi:10.1093/gbe/evv183](https://doi.org/10.1093/gbe/evv183)).

The paper and project do not test exactly the same biological contrasts.
Consequently, paper numbers below are context, not expected outcomes or
success criteria for this reanalysis.

## Data and workflow

The metadata sheet lists 20 paired-end SRA runs:

- *D. sechellia*, Taiwan: 6 lanes/runs
- *D. sechellia*, Japan: 6 lanes/runs
- *D. simulans*, Japan: 6 lanes/runs
- *D. melanogaster*, Taiwan: 2 runs (one per sex)

Runs sharing a `library_id` are sequencing lanes from the same library, not
independent biological replicates. The sample sheet and provenance are
documented in [`data/metadata/README.md`](data/metadata/README.md).

The implemented pipeline covers read preparation and QC (Steps 1–2),
reference preparation/alignment/counting (Steps 3–5), one-to-one ortholog
count merging (Step 6), differential-expression analysis (Step 7), and
interpretation/visualization (Step 8). See the [pipeline plan](docs/pipeline-plan.en.md)
and [code guide](code/README.md) for commands and assumptions.

## Results confirmed from the server run

The following values and outputs were explicitly reported from the completed
server run:

| Stage | Confirmed result |
| --- | --- |
| Step 6 | 10,022 complete orthologs written; 13 incomplete orthologs excluded |
| Step 7 | Four NOISeq result tables and two DESeq2 result tables written |
| Step 8 interpretation | Summary/count plots, NOISeq M-D plots, DESeq2 volcano plots, and sex-overlap plots written as PDF and PNG |
| Chemosensory enrichment | Not run; no curated ortholog-to-family annotation list was supplied |

### Differential-expression totals

The following are the results reported by Step 8. `n_tested` counts rows with
a usable test statistic; up/down counts are oriented to the named test group.

| Method | Comparison | Sex/model | Tested | Significant | Up in test group | Down in test group | Criterion |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| NOISeq | Dsec Japan vs Dsim Japan | Female | 9,865 | 812 | 430 | 382 | `prob >= 0.95` |
| NOISeq | Dsec Japan vs Dsim Japan | Male | 9,925 | 1,560 | 543 | 1,017 | `prob >= 0.95` |
| NOISeq | Dsec Taiwan vs Dsec Japan | Female | 9,767 | 161 | 28 | 133 | `prob >= 0.95` |
| NOISeq | Dsec Taiwan vs Dsec Japan | Male | 9,865 | 163 | 23 | 140 | `prob >= 0.95` |
| DESeq2 | Dsec Japan vs Dsim Japan | Combined model | 9,983 | 3,647 | 1,876 | 1,771 | `padj < 0.05` |
| DESeq2 | Dsec Taiwan vs Dsec Japan | Combined model | 9,983 | 1,047 | 274 | 773 | `padj < 0.05` |

NOISeq's sex-stratified Japan species contrast returned substantially more
calls in males (1,560) than females (812). The Taiwan-versus-Japan contrast
within Dsec returned 161 female and 163 male calls. DESeq2's shared-effects
model returned 3,647 calls for the Japan species contrast and 1,047 for the
within-Dsec population contrast. These method totals should not be treated as
directly interchangeable: NOISeq and DESeq2 use different statistics and
criteria, and DESeq2 pools sex effects in this model.

### NOISeq direction overlap between sexes

| Comparison | Direction | Male only | Shared | Female only | Male total | Female total |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Dsec Japan vs Dsim Japan | Up | 157 | 386 | 44 | 543 | 430 |
| Dsec Japan vs Dsim Japan | Down | 659 | 358 | 24 | 1,017 | 382 |
| Dsec Taiwan vs Dsec Japan | Up | 7 | 16 | 12 | 23 | 28 |
| Dsec Taiwan vs Dsec Japan | Down | 64 | 76 | 57 | 140 | 133 |

The sex-overlap values compare significant genes with the same effect
direction in the two sex-specific NOISeq analyses. They are not additional
independent tests and do not establish a sex interaction.

The server's detailed tables are `results/step8/step8_de_summary.tsv` and
`results/step8/step8_noi_sex_overlap.tsv`; the interpretation and caveats are
in `results/step8/step8_report.txt`.

The initial Step 6 command supplied only Dsec and Dsim count tables. Therefore
the current merged matrix, and heatmaps made from it, will not include the
Dmel libraries unless Step 6 is rerun with `--dmel-counts`. Dmel is available
in the metadata and its species-specific count table was produced during
alignment/counting.

## Comparison with Shiao et al. (2015)

### What the paper reported

- The paper compared Dsec with both *D. melanogaster* and *D. simulans*,
  separately for males and females: four species-by-sex comparisons.
- Its orthologous gene set contained 10,034 single-copy genes. Eight
  chemosensory genes were excluded from that differential-expression set
  because of duplication, gene loss, or uncertain orthology.
- Using NOISeq probability `q >= 0.95`, the intersection across the four
  comparisons contained 147 genes upregulated and 84 downregulated in Dsec
  (231 total).
- Of those 231 genes, 18 were chemosensory: 13 upregulated and 5
  downregulated. The paper reported 7.8% chemosensory genes overall and a
  larger proportion among upregulated genes.
- Notable reported candidates included strong upregulation of `Obp50a`,
  `Or85c`, and `Ir84a`. The authors emphasized that expression patterns alone
  do not prove a gene's causal role in host adaptation.
- Figures 2–4 show Or, Ir, and Obp family heatmaps. Supplementary figures
  include Gr and broader transcriptome profiles. The paper ranked FPKM values
  within gene families and used hierarchical clustering with pvclust
  multiscale-bootstrap AU/BP support. Its heatmaps showed divergent Or and Ir
  profiles; Obp profiles also differed, while Gr and the remaining
  transcriptome did not show significant divergence in the reported analysis.

### How our analysis differs

Our Step 7 comparisons are:

1. Dsec Japan versus Dsim Japan, separately by sex in NOISeq and with a
   shared-effects DESeq2 contrast.
2. Dsec Taiwan versus Dsec Japan, separately by sex in NOISeq and with a
   shared-effects DESeq2 contrast.

The second is a population/strain comparison within Dsec, not a comparison
between species. Our workflow uses featureCounts-derived integer counts,
NOISeq and DESeq2; it does not reproduce the paper's Cufflinks/FPKM analysis.
DESeq2 sums sequencing lanes by `library_id`; technical lanes should not be
counted as independent biological replicates. The sample structure and small
number of independent libraries limit statistical power, so interpret
significance cautiously.

The paper's 231 genes are an intersection over four different contrasts and
cannot be directly compared with a single project contrast. Similarly, 10,022
merged rows versus the paper's 10,034 orthologs is not by itself a biological
result: annotation versions, count availability, and inclusion/exclusion
rules may differ.

Our current summary does not identify which of the significant orthologs are
chemosensory genes. A family-level comparison with the paper's 18
chemosensory genes requires a curated ortholog-to-family annotation; the
enrichment test was explicitly skipped without it. Also, the numeric NOISeq
overlaps above do not reproduce the paper's four-way intersection of 147 up
and 84 down genes.

### Heatmap interpretation

[`code/s8_heatmaps.R`](code/s8_heatmaps.R) creates rank-based family panels
for Obp, Or, Ir, and Gr, plus a separate top-variable-ortholog panel. It sums
technical lanes, converts counts to CPM, and ranks expression within each
family for each available library. This follows the paper's rank-heatmap
presentation but is not a numerical reproduction: the source values,
available species, and clustering support differ. The script does not
calculate pvclust AU/BP bootstrap probabilities, and the top-variable panel is
a subset of the merged one-to-one ortholog matrix rather than the complete
transcriptome.

Run both Step 8 scripts after their inputs are ready:

```sh
pixi run Rscript code/s8_interpret_results.R
pixi run Rscript code/s8_heatmaps.R
```

For paper-like three-species heatmaps, first rebuild the merged count matrix
with the Dmel count table as described in the
[Step 8 code guide](code/README.md). If `ortholog_id` values are not gene
symbols beginning with `Obp`, `Or`, `Ir`, or `Gr`, pass a curated
`--annotations` TSV containing `ortholog_id` and `family` columns (and
optionally `gene_name`).

## Reproducibility and interpretation

Generated count matrices, differential-expression tables, and plots are
excluded from Git. Preserve the server's `results/` outputs and the
`step7_sessionInfo.txt` / `step8*_sessionInfo.txt` records alongside any
presentation or submitted report. To add exact project gene totals to this
report, use the generated `step8_de_summary.tsv`; do not infer them from the
paper's values.

### Reference

Shiao, M.-S. et al. (2015). “Expression Divergence of Chemosensory Genes
between *Drosophila sechellia* and Its Sibling Species and Its Implications for
Host Shift.” *Genome Biology and Evolution* 7(10):2843–2858.
[https://doi.org/10.1093/gbe/evv183](https://doi.org/10.1093/gbe/evv183).
