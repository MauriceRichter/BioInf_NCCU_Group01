# Final project results

## Research question

This project analyzes antennal RNA-seq data for *Drosophila sechellia* and
compares gene-expression patterns with Shiao et al. (2015), “Expression
Divergence of Chemosensory Genes between *Drosophila sechellia* and Its
Sibling Species and Its Implications for Host Shift” (*Genome Biology and
Evolution* 7:2843–2858,
[doi:10.1093/gbe/evv183](https://doi.org/10.1093/gbe/evv183)).

Our contrasts differ from the paper's, so the published results are context,
not expected outcomes or success criteria for this analysis.

## Data and completed workflow

The sample sheet contains 20 paired-end SRA runs: Dsec Taiwan, Dsec Japan,
Dsim Japan, and Dmel Taiwan. The selected Step 6 merge used the Dsec and Dsim
count tables only. Consequently, the current Step 7 results and heatmaps
contain Dsec and Dsim data, not Dmel.

The analysis ran through read QC (Steps 1–2), reference preparation and
alignment/counting (Steps 3–5), ortholog merging (Step 6), differential
expression (Step 7), and interpretation (Step 8). Curated outputs are
committed under [`results/`](results/). Raw FASTQ files, reference indexes,
and large alignment intermediates remain outside Git.

| Stage | Result |
| --- | --- |
| QC | FastQC reports for the sequenced read ends and a MultiQC report are under [`results/qc/`](results/qc/). The reports are provided for inspection; this README does not claim all QC checks passed. |
| Step 6 | 10,022 complete orthologs written; 13 incomplete orthologs excluded. |
| Step 7 | Four sex-stratified NOISeq tables and two DESeq2 tables. |
| Step 8 | Summary tables, report, and plots are under [`results/step8/`](results/step8/) and [`results/figures/`](results/figures/). Chemosensory enrichment was skipped because a curated ortholog-to-family list was not supplied. |

## Differential-expression results

These are the Step 8 summary values. Direction is relative to the named test
group. NOISeq uses a probability cutoff; DESeq2 uses adjusted p-values, so
their counts are not directly interchangeable.

| Method | Comparison | Sex/model | Tested | Significant | Up in test group | Down in test group | Criterion |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| NOISeq | Dsec Japan vs Dsim Japan | Female | 9,865 | 812 | 430 | 382 | `prob >= 0.95` |
| NOISeq | Dsec Japan vs Dsim Japan | Male | 9,925 | 1,560 | 543 | 1,017 | `prob >= 0.95` |
| NOISeq | Dsec Taiwan vs Dsec Japan | Female | 9,767 | 161 | 28 | 133 | `prob >= 0.95` |
| NOISeq | Dsec Taiwan vs Dsec Japan | Male | 9,865 | 163 | 23 | 140 | `prob >= 0.95` |
| DESeq2 | Dsec Japan vs Dsim Japan | Combined model | 9,983 | 3,647 | 1,876 | 1,771 | `padj < 0.05` |
| DESeq2 | Dsec Taiwan vs Dsec Japan | Combined model | 9,983 | 1,047 | 274 | 773 | `padj < 0.05` |

The Japan species comparison returned more NOISeq calls in males than
females. The Taiwan-versus-Japan comparison within Dsec returned similar
numbers in the two sexes. These are descriptive patterns, not evidence of a
sex interaction.

### NOISeq direction overlap between sexes

The overlap counts below include significant genes called in the same
direction in the male and female NOISeq analyses.

| Comparison | Direction | Male only | Shared | Female only | Male total | Female total |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Dsec Japan vs Dsim Japan | Up | 157 | 386 | 44 | 543 | 430 |
| Dsec Japan vs Dsim Japan | Down | 659 | 358 | 24 | 1,017 | 382 |
| Dsec Taiwan vs Dsec Japan | Up | 7 | 16 | 12 | 23 | 28 |
| Dsec Taiwan vs Dsec Japan | Down | 64 | 76 | 57 | 140 | 133 |

The overlap is not an additional test and does not establish a sex effect.
The DESeq2 model pools sexes with shared effects and assumes no
sex-by-comparison interaction. It has few library-level samples; interpret
all significance calls cautiously.

Detailed files:

- [Differential-expression summary](results/step8/step8_de_summary.tsv)
- [NOISeq sex-overlap table](results/step8/step8_noi_sex_overlap.tsv)
- [Step 8 interpretation report](results/step8/step8_report.txt)
- [All differential-expression tables](results/differential/)

## Figures

Step 8 plots and their PDF versions are in [`results/figures/`](results/figures/):

- [Significant-call totals (PNG)](results/figures/step8_significant_counts.png)
- [NOISeq sex overlap (PNG)](results/figures/step8_noi_sex_overlap.png)
- [NOISeq M-D plots (PDF)](results/figures/step8_noi_md.pdf)
- [DESeq2 volcano plots (PDF)](results/figures/step8_deseq2_volcano.pdf)
- [Top-variable ortholog heatmap (PNG)](results/figures/step8_heatmap_top_variable_orthologs.png)
- Family heatmaps: [Obp](results/figures/step8_heatmap_Obp_rank.png),
  [Or](results/figures/step8_heatmap_Or_rank.png),
  [Ir](results/figures/step8_heatmap_Ir_rank.png), and
  [Gr](results/figures/step8_heatmap_Gr_rank.png)

**Heatmap status:** the checked-in family heatmaps and their manifest were
generated using a broad prefix rule that included unrelated symbols such as
`orb` and `grass`. The heatmap script now uses stricter standard gene-symbol
patterns. Rerun it on the server before presenting or interpreting those four
family panels:

```sh
pixi run Rscript code/s8_heatmaps.R
```

The script aggregates technical lanes by `library_id`, calculates CPM, and
ranks each family within each library. The top-variable panel is a separate
view of the most variable orthologs in the merged matrix. These plots are
analogous to the paper's heatmaps, not reproductions: they use count-derived
CPM rather than FPKM and do not compute pvclust AU/BP bootstrap support.
The current matrix includes six Dsec/Dsim libraries and no Dmel.

## Comparison with Shiao et al. (2015)

The paper compared Dsec with both *D. melanogaster* and *D. simulans*,
separately for males and females: four species-by-sex comparisons. Its
ortholog set contained 10,034 single-copy genes; eight chemosensory genes
were excluded because of duplication, gene loss, or uncertain orthology.
Using NOISeq `q >= 0.95`, the intersection across all four comparisons
contained 147 genes upregulated and 84 downregulated in Dsec (231 total).
Eighteen of those genes were chemosensory (13 up, 5 down; 7.8% overall).
The paper highlighted candidates including `Obp50a`, `Or85c`, and `Ir84a`.

The project instead tests Dsec Japan vs Dsim Japan and Dsec Taiwan vs Dsec
Japan. The latter is a within-species population comparison. Our pipeline
uses featureCounts-derived integer counts, NOISeq, and DESeq2 rather than the
paper's Cufflinks/FPKM workflow. The paper's 231 genes are an intersection
over four different contrasts and cannot be directly compared with any one
of our totals. The 10,022 merged orthologs likewise should not be read as a
biological difference from the paper's 10,034: annotation versions and
inclusion rules may differ.

No direct overlap with the paper's 231 genes or chemosensory enrichment was
computed. Both require a curated gene-list/ortholog crosswalk; the enrichment
script explicitly skipped its test when no chemosensory list was supplied.
The current family plots also need regeneration before they can support
family-level interpretation.

## Reproducibility

Run the interpretation and heatmap steps from the repository root after
Step 7:

```sh
pixi run Rscript code/s8_interpret_results.R
pixi run Rscript code/s8_heatmaps.R
```

The script usage, input requirements, and limitations are documented in
[`code/README.md`](code/README.md) and the
[pipeline plan](docs/pipeline-plan.en.md). R session and package versions
used for the server run are recorded in
[`results/differential/step7_sessionInfo.txt`](results/differential/step7_sessionInfo.txt)
and [`results/step8/`](results/step8/).

### Reference

Shiao, M.-S. et al. (2015). “Expression Divergence of Chemosensory Genes
between *Drosophila sechellia* and Its Sibling Species and Its Implications
for Host Shift.” *Genome Biology and Evolution* 7(10):2843–2858.
[https://doi.org/10.1093/gbe/evv183](https://doi.org/10.1093/gbe/evv183).
