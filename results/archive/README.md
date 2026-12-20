# Archived results

Earlier versions of Steps 6–8, kept for reference. **Do not use them in the
report.** The final results are in `results/counts/`, `results/differential/`,
`results/step8/` and `results/figures/`.

| Folder | Gene length correction | Dsec vs Dmel |
| --- | --- | --- |
| `raw_counts/` | No | No |
| `length_corrected/` | Yes | No |
| Final results (not in this folder) | Yes | Yes |

- `counts/` holds the Dsec/Dsim count matrix that both versions were made from.
  The final matrix has the same values plus two Dmel columns.
- The Step 7 tables in `length_corrected/` are identical to the final ones.
- The four family heatmaps in `raw_counts/figures/` were made with an old name
  rule that also matched unrelated genes such as `orb` and `grass`.
- Reports in these folders name the directories used when they were made.

To rebuild the `raw_counts/` tables from the repository root:

```sh
pixi run Rscript code/s7_differential_expression.R \
  --counts results/archive/counts/ortholog_counts.tsv --lengths none \
  --out-dir results/archive/raw_counts/differential
```
