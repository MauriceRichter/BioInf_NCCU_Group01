# Gene counts

Store gene-level count matrices and their provenance here. Keep unnormalised
counts available for Step 7. Step 6,
[`s6_merge_orthologs.py`](../../code/s6_merge_orthologs.py), writes
`ortholog_counts.tsv` and records ortholog rows missing a required gene ID or
count-table match in `ortholog_counts_excluded.tsv`. The matrix covers Dmel, Dsec
and Dsim (20 runs). `ortholog_counts_lengths.tsv` lists each ortholog's annotated
exon length (bp) in every species.

`test/` holds count tables from the small test data (first 100,000 read pairs per
run); do not use them as results.
