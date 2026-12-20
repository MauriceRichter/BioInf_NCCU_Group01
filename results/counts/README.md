# Gene counts

Store gene-level count matrices and their provenance here. Keep unnormalised
counts available for Step 7. Step 6,
[`s6_merge_orthologs.py`](../../code/s6_merge_orthologs.py), writes
`ortholog_counts.tsv` and records ortholog rows missing a required Dsec/Dsim
gene ID or count-table match in `ortholog_counts_excluded.tsv`. Dmel is
optional for the selected project scope. `ortholog_counts_lengths.tsv` lists
each ortholog's annotated exon length (bp) in every merged species.
The `ortholog_counts_with_dmel*` files are the same tables with Dmel included.
