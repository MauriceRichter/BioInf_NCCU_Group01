# What step3-5 will hand over for steps 6–7

**Three count tables, one per species**: rows are genes, columns are runs, values are integer read-pair counts.

| File | Content |
|---|---|
| `dmel_counts.tsv` | *D. melanogaster*, 2 runs |
| `dsec_counts.tsv` | *D. sechellia*, 12 runs |
| `dsim_counts.tsv` | *D. simulans*, 6 runs |

Format (tab-separated):

```
gene_id      length  SRR1952772  SRR1952773  ...
FBgn0179857  702     0           1           ...
```

- `gene_id`: each species' own FBgn, the same IDs as the `Dmel` / `Dsec` / `Dsim` columns of the ortholog CSV.
- `length`: gene length in bp (for FPKM or NOISeq).
- One column per run (lane); lanes are not merged. Group them by `library_id` in `data/metadata/sample_sheet_template.csv`.
- Raw counts, so they work for both NOISeq and DESeq2. Made with HISAT2 + featureCounts, unstranded, multi-mapping reads not counted.

**Important: use the updated sample sheet from `yunyi_Dev`**

The sample sheet on `Maurice_Dev` is out of date, and the count tables follow the new one:

- It has a `biological_replicate` column (1/2/3). These are **not** biological replicates: rep1–3 are the same library sequenced on three lanes, i.e. **technical replicates** (paper Methods: "sequencing data from three lanes as technical repeats"). The new sheet replaces that column with `library_id` + `lane`.
- It has 18 runs. The new sheet adds the 2 *D. melanogaster* runs (SRR5638358, SRR5638359; GSE99545), so 20 runs. Dmel has **only 1 lane per sex**, so no replicates (the paper simulated them with NOISeq-sim).

**Reference versions**: Dmel r5.48, Dsec r1.3, Dsim r1.3 (same as the paper). The gene IDs only match the ortholog CSV for these releases.

**When**

- **Test-data version** (first 100,000 read pairs per run): in `results/counts/test/` on `yunyi_Dev`, same format as the final one. You can start with it now.
- **Full-data version**: I am now running **1 of the 20 runs** on the AUP server to measure how long one run takes. From that I will estimate the time for all 20 runs (my rough guess: several hours, possibly up to half a day) and send you an expected date. I'll tell you when the tables are in the repo.

**Good to know**: only 10,022 orthologs have IDs in all three annotations, and library sizes differ a lot between samples (Taiwan Dsec has many rRNA reads).
