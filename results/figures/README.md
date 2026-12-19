# Figures

Store final, reproducible figures for the report or presentation here.
[`s8_interpret_results.R`](../../code/s8_interpret_results.R) writes PDF and
PNG summaries here, including NOISeq M-D plots, DESeq2 volcano plots, and
male/female gene-set overlap diagrams.

[`s8_heatmaps.R`](../../code/s8_heatmaps.R) adds family-ranked Obp, Or, Ir,
and Gr heatmaps and a top-variable-ortholog heatmap, also as PDF and PNG.
Check `results/step8/step8_heatmap_report.txt` for the samples and method
used; Dmel appears only when its runs are in the Step 6 count matrix.

The checked-in family heatmaps were generated before family recognition was
restricted to standard gene-symbol patterns. Treat those four family panels
as provisional and rerun `pixi run Rscript code/s8_heatmaps.R` from the
repository root to refresh them and their manifest before presentation. The
top-variable-ortholog heatmap is not affected by family-name matching.
