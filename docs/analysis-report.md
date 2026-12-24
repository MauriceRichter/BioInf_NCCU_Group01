# Final project results

## Research question

This project analyzes antennal RNA-seq data for *Drosophila sechellia* and
compares gene-expression patterns with Shiao et al. (2015), “Expression
Divergence of Chemosensory Genes between *Drosophila sechellia* and Its
Sibling Species and Its Implications for Host Shift” (*Genome Biology and
Evolution* 7:2843–2858,
[doi:10.1093/gbe/evv183](https://doi.org/10.1093/gbe/evv183)).

We run the paper's four comparisons (Dsec vs Dmel and Dsec vs Dsim, in each sex)
with newer tools, and add a comparison between the two Dsec populations.

## Data and completed workflow

The sample sheet contains 20 paired-end SRA runs: Dsec Taiwan, Dsec Japan,
Dsim Japan, and Dmel Taiwan. All three species are in the merged count matrix.

The analysis ran through read QC (Steps 1–2), reference preparation and
alignment/counting (Steps 3–5), ortholog merging (Step 6), differential
expression (Step 7), and interpretation (Step 8). Curated outputs are
committed under [`results/`](../results/). Raw FASTQ files, reference indexes,
and large alignment intermediates remain outside Git.

| Stage | Result |
| --- | --- |
| QC | FastQC reports for the sequenced read ends and a MultiQC report are under [`results/qc/`](../results/qc/). The reports are provided for inspection; this README does not claim all QC checks passed. |
| Step 6 | 10,022 complete orthologs written; 13 incomplete orthologs excluded. |
| Step 7 | Six sex-stratified NOISeq tables and two DESeq2 tables, corrected for gene length. |
| Step 8 | Summary tables, report, and plots are under [`results/step8/`](../results/step8/) and [`results/figures/`](../results/figures/). They include the four-way overlap and the chemosensory enrichment test. |

## Differential-expression results

These are the Step 8 summary values. Direction is relative to the named test
group. NOISeq uses a probability cutoff; DESeq2 uses adjusted p-values, so
their counts are not directly interchangeable.

| Method | Comparison | Sex/model | Tested | Significant | Up in test group | Down in test group | Criterion |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| NOISeq | Dsec Taiwan vs Dmel Taiwan | Female | 9,637 | 921 | 485 | 436 | `prob >= 0.95` |
| NOISeq | Dsec Taiwan vs Dmel Taiwan | Male | 9,639 | 903 | 492 | 411 | `prob >= 0.95` |
| NOISeq | Dsec Japan vs Dsim Japan | Female | 9,865 | 415 | 206 | 209 | `prob >= 0.95` |
| NOISeq | Dsec Japan vs Dsim Japan | Male | 9,925 | 1,189 | 386 | 803 | `prob >= 0.95` |
| NOISeq | Dsec Taiwan vs Dsec Japan | Female | 9,767 | 115 | 10 | 105 | `prob >= 0.95` |
| NOISeq | Dsec Taiwan vs Dsec Japan | Male | 9,865 | 127 | 10 | 117 | `prob >= 0.95` |
| DESeq2 | Dsec Japan vs Dsim Japan | Combined model | 9,983 | 4,627 | 2,304 | 2,323 | `padj < 0.05` |
| DESeq2 | Dsec Taiwan vs Dsec Japan | Combined model | 9,983 | 1,982 | 795 | 1,187 | `padj < 0.05` |

The Japan species comparison returned more NOISeq calls in males than females.
The other two comparisons returned similar numbers in the two sexes. These are
descriptive patterns, not evidence of a sex interaction.

All results are corrected for gene length, because about half of the orthologs
have different annotated lengths in Dsec and Dsim. The
[Step 7 notes](../results/differential/README.md) show the effect of this correction.
Dmel has one lane per sex, so three lanes were simulated from it, and DESeq2 does
not use Dmel.

### NOISeq direction overlap between sexes

The overlap counts below include significant genes called in the same
direction in the male and female NOISeq analyses.

| Comparison | Direction | Male only | Shared | Female only | Male total | Female total |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Dsec Taiwan vs Dmel Taiwan | Up | 48 | 444 | 41 | 492 | 485 |
| Dsec Taiwan vs Dmel Taiwan | Down | 45 | 366 | 70 | 411 | 436 |
| Dsec Japan vs Dsim Japan | Up | 205 | 181 | 25 | 386 | 206 |
| Dsec Japan vs Dsim Japan | Down | 607 | 196 | 13 | 803 | 209 |
| Dsec Taiwan vs Dsec Japan | Up | 4 | 6 | 4 | 10 | 10 |
| Dsec Taiwan vs Dsec Japan | Down | 65 | 52 | 53 | 117 | 105 |

The overlap is not an additional test and does not establish a sex effect.
The DESeq2 model pools sexes with shared effects and assumes no
sex-by-comparison interaction. It has few library-level samples; interpret
all significance calls cautiously.

Detailed files:

- [Differential-expression summary](../results/step8/step8_de_summary.tsv)
- [NOISeq sex-overlap table](../results/step8/step8_noi_sex_overlap.tsv)
- [Genes significant in all four species comparisons](../results/step8/step8_four_way_genes.tsv)
- [Enrichment among those genes](../results/step8/step8_four_way_enrichment.tsv) and
  [in each comparison](../results/step8/step8_chemosensory_enrichment.tsv)
- [Step 8 interpretation report](../results/step8/step8_report.txt)
- [All differential-expression tables](../results/differential/)

## Figures

Step 8 plots and their PDF versions are in [`results/figures/`](../results/figures/):

- [Significant-call totals (PNG)](../results/figures/step8_significant_counts.png)
- [NOISeq sex overlap (PNG)](../results/figures/step8_noi_sex_overlap.png)
- [Four-way Venn diagram, same layout as the paper's Fig. 1 (PNG)](../results/figures/step8_four_way_venn.png)
- [Four-way overlap (PNG)](../results/figures/step8_four_way_overlap.png)
- [Four-way chemosensory enrichment (PNG)](../results/figures/step8_four_way_enrichment.png)
- [Chemosensory enrichment by comparison (PNG)](../results/figures/step8_chemosensory_enrichment.png)
- [NOISeq M-D plots (PDF)](../results/figures/step8_noi_md.pdf)
- [DESeq2 volcano plots (PDF)](../results/figures/step8_deseq2_volcano.pdf)
- [Top-variable ortholog heatmap (PNG)](../results/figures/step8_heatmap_top_variable_orthologs.png)
- Family heatmaps: [Obp](../results/figures/step8_heatmap_Obp_rank.png),
  [Or](../results/figures/step8_heatmap_Or_rank.png),
  [Ir](../results/figures/step8_heatmap_Ir_rank.png), and
  [Gr](../results/figures/step8_heatmap_Gr_rank.png)

The heatmap script sums technical lanes by `library_id`, calculates TPM, and ranks
each family within each library. The top-variable panel is a separate view of the
most variable orthologs in the merged matrix. The matrix has eight libraries from
the three species. These plots are analogous to the paper's heatmaps, not
reproductions: they use count-derived TPM rather than FPKM and do not compute
pvclust AU/BP bootstrap support.

## Comparison with Shiao et al. (2015)

The paper compared Dsec with both *D. melanogaster* and *D. simulans*,
separately for males and females: four species-by-sex comparisons. Its
ortholog set contained 10,034 single-copy genes; eight chemosensory genes
were excluded because of duplication, gene loss, or uncertain orthology.
Using NOISeq `q >= 0.95`, the intersection across all four comparisons
contained 147 genes upregulated and 84 downregulated in Dsec (231 total).
Eighteen of those genes were chemosensory (13 up, 5 down; 7.8% overall).
The paper highlighted candidates including `Obp50a`, `Or85c`, and `Ir84a`.

We ran the same four comparisons:

| | Paper | This project |
| --- | ---: | ---: |
| Dsec vs Dmel, male | 985 | 903 |
| Dsec vs Dmel, female | 1,142 | 921 |
| Dsec vs Dsim, male | 1,254 | 1,189 |
| Dsec vs Dsim, female | 751 | 415 |
| All four, same direction (up + down) | 147 + 84 = 231 | 70 + 71 = 141 |
| Chemosensory genes in that set | 18 | 8 |
| Chemosensory enrichment (fold over chance) | 4.3 | 2.9 |

- **Chemosensory genes are over-represented, as in the paper, but less strongly.**
  The one-sided Fisher p-value is 0.006 (0.022 after BH adjustment). Obp genes
  carry the signal; no other family is significant alone.
- **The eight genes** are `CheA87a`, `Obp19a`, `Obp50a`, `Obp56d` and `Or85c`
  (higher in Dsec), and `Obp56e`, `Obp99c` and `Obp99d` (lower).
- **We find fewer genes than the paper.** The methods differ: we use featureCounts
  counts instead of Cufflinks FPKM, and newer versions of the tools. The exact
  cause is not known.
- **Overlapping Dmel genes are a known problem.** featureCounts discards reads that
  fall on two genes, so some Dmel genes look lower than they are. Five of the 141
  genes need caution: `CG30100`, `CG30343`, `Ctr1B`, `JhI-26` and `Pmi`. See the
  [Step 7 notes](../results/differential/README.md).
- **Gene-level agreement.** Comparing the four-way gene list with supplementary
  Tables S11 and S12 identified 91 shared genes. All agreed in direction (52
  higher and 39 lower in Dsec). The remaining 50 appeared only in our set and
  140 only in the paper. Matching by gene name and by the three species’ FlyBase
  ID combination gave the same overlap. [Paper supplementary files](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4684695/supplementaryFiles).

## Reproducibility

Run Steps 7 and 8 from the repository root. The defaults reproduce the results
above from the count matrix in `results/counts/`:

```sh
pixi run Rscript code/s7_differential_expression.R
pixi run Rscript code/s8_interpret_results.R
pixi run Rscript code/s8_heatmaps.R
```

The script usage, input requirements, and limitations are documented in
[`code/README.md`](../code/README.md) and the
[pipeline plan](pipeline-plan.en.md). R session and package versions
used are recorded in
[`results/differential/step7_sessionInfo.txt`](../results/differential/step7_sessionInfo.txt)
and [`results/step8/`](../results/step8/).

### Reference

Shiao, M.-S. et al. (2015). “Expression Divergence of Chemosensory Genes
between *Drosophila sechellia* and Its Sibling Species and Its Implications
for Host Shift.” *Genome Biology and Evolution* 7(10):2843–2858.
[https://doi.org/10.1093/gbe/evv183](https://doi.org/10.1093/gbe/evv183).
