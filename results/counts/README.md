# Gene counts

Store gene-level count matrices and their provenance here. Keep unnormalised
counts available for Step 7. Step 6,
[`03_merge_orthologs.py`](../../code/03_merge_orthologs.py), writes
`ortholog_counts.tsv` and records ortholog rows missing a required Dsec/Dsim
gene ID or count-table match in `ortholog_counts_excluded.tsv`. Dmel is
optional for the selected project scope.
