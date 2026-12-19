# Differential expression

Step 7 is implemented in
[`s7_differential_expression.R`](../../code/s7_differential_expression.R).
It reads the merged raw-count matrix from
[`s6_merge_orthologs.py`](../../code/s6_merge_orthologs.py) and the sample
sheet, then writes NOISeq and DESeq2 result tables here.

The project-scope comparisons are Dsec Japan vs Dsim Japan and Dsec Taiwan vs
Dsec Japan. NOISeq results are split by sex and use technical lanes as
exploratory replicates. DESeq2 sums lanes by `library_id` and fits shared
species/population effects adjusted for sex. The model assumes no sex-by-group
interaction and has few library-level samples; document this limitation when
interpreting results. No DESeq2 significance cutoff is applied by the script.

`step7_sessionInfo.txt` records the R and package versions used for the run.

## Length-corrected results

`length_corrected/` holds the results of Step 7 with `--lengths`. NOISeq genes
with probability >= 0.95:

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
