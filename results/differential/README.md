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

## Length-corrected NOISeq results

`length_corrected/` holds NOISeq results computed from reads per kilobase
(Step 7 with `--lengths`). Genes with probability >= 0.95:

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
