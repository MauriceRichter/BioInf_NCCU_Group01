# Gene counts

Store gene-level count matrices and their provenance here. Keep unnormalised
counts available as the DESeq2 input. Step 6 writes
`ortholog_counts.tsv` and records ortholog rows missing a species gene ID or
count-table match in `ortholog_counts_excluded.tsv`.
