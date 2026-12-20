# Differential expression

Step 7 is implemented in
[`s7_differential_expression.R`](../../code/s7_differential_expression.R).
It reads the merged raw-count matrix from
[`s6_merge_orthologs.py`](../../code/s6_merge_orthologs.py) and the sample
sheet, then writes NOISeq and DESeq2 result tables here.

The comparisons are Dsec Taiwan vs Dmel Taiwan (NOISeq only), Dsec Japan vs Dsim
Japan, and Dsec Taiwan vs Dsec Japan. All results are corrected for gene length.
NOISeq results are split by sex and use technical lanes as
exploratory replicates. DESeq2 sums lanes by `library_id` and fits shared
species/population effects adjusted for sex. The model assumes no sex-by-group
interaction and has few library-level samples; document this limitation when
interpreting results. No DESeq2 significance cutoff is applied by the script.

`step7_sessionInfo.txt` records the R and package versions used for the run.

## Effect of the length correction

NOISeq genes with probability >= 0.95. The raw-count results are in
[`results/archive/raw_counts/`](../archive/README.md).

| Comparison | Sex | Raw counts | Length-corrected |
| --- | --- | ---: | ---: |
| Dsec Japan vs Dsim Japan | female | 812 | 415 |
| Dsec Japan vs Dsim Japan | male | 1,560 | 1,189 |
| Dsec Taiwan vs Dsec Japan | female | 161 | 115 |
| Dsec Taiwan vs Dsec Japan | male | 163 | 127 |

In the between-species comparison, the correlation between log2 fold change
and log2 length ratio falls from 0.28 to 0.01 (female) and from 0.29 to 0.04
(male). Taiwan and Japan share one annotation, so length cannot bias their fold
changes; those lists change only because NOISeq also uses the absolute
expression difference, which is now per kilobase.

For DESeq2 (Dsec vs Dsim), the same correlation falls from 0.31 to 0.03. Do not
compare its gene totals before and after correction: with lengths, DESeq2's
default dispersion fit fails and it switches to a local fit, which changes the
totals far more than the length correction does. Of the 377 genes that NOISeq
calls in both sexes with the same direction (Dsec Japan vs Dsim Japan), 376 are
also significant in DESeq2 (adjusted p < 0.05) in that direction. Both methods
use the same reads, so this is agreement between methods, not independent
confirmation.

## Comparison with the paper

Number of significant genes in the paper's four comparisons:

| Comparison | Paper | This project |
| --- | ---: | ---: |
| Dsec vs Dmel, male | 985 | 903 |
| Dsec vs Dmel, female | 1,142 | 921 |
| Dsec vs Dsim, male | 1,254 | 1,189 |
| Dsec vs Dsim, female | 751 | 415 |
| All four, same direction (up + down) | 147 + 84 = 231 | 70 + 71 = 141 |

**Known problem: overlapping Dmel genes.** featureCounts discards reads that fall
on exons of two genes. The Dmel annotation has many overlapping genes, so about
120 orthologs get almost no Dmel reads (FPKM < 0.1) while Dsec is at 5 FPKM or
more. The authors' own Dmel values are 1 FPKM or more for 76 (male) and 79
(female) of them, so those genes look higher in Dsec by mistake. The four-way set
is affected much less: 5 of its 141 genes have over half of their Dmel exons
overlapped (CG30100, CG30343, Ctr1B, JhI-26, Pmi).

## Chemosensory enrichment

Are chemosensory genes over-represented among the genes significant in all four
comparisons? Tables are in `results/step8/`.

| | Paper | This project |
| --- | ---: | ---: |
| Chemosensory genes / significant genes | 18 / 231 | 8 / 141 |
| Chemosensory genes / background genes | 177 / 9,844 | 195 / 9,997 |
| Fold over chance | 4.3 | 2.9 |

The one-sided Fisher p-value is 0.006 (0.022 after BH). Obp genes carry the signal
(6 genes, 9.2-fold); no other family is significant alone. The eight genes are
CheA87a, Obp19a, Obp50a, Obp56d, Or85c (higher in Dsec) and Obp56e, Obp99c, Obp99d
(lower). In NOISeq, each of the four species comparisons is also enriched, while
Dsec Taiwan vs Dsec Japan is not. DESeq2 shows no significant enrichment for Dsec vs
Dsim (p = 0.07), where it calls 4,627 genes significant.
