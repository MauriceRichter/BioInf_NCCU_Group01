# Differential expression

Step 7 is implemented in
[`04_differential_expression.R`](../../code/04_differential_expression.R).
It reads the merged raw-count matrix from
[`03_merge_orthologs.py`](../../code/03_merge_orthologs.py) and the sample
sheet, then writes NOISeq and DESeq2 result tables here.

The project-scope comparisons are Dsec Japan vs Dsim Japan and Dsec Taiwan vs
Dsec Japan. NOISeq results are split by sex and use technical lanes as
exploratory replicates. DESeq2 sums lanes by `library_id` and fits shared
species/population effects adjusted for sex. The model assumes no sex-by-group
interaction and has few library-level samples; document this limitation when
interpreting results. No DESeq2 significance cutoff is applied by the script.

`step7_sessionInfo.txt` records the R and package versions used for the run.
