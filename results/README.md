# Results

## Analysis scope

Step 7 makes three comparisons:

- *D. sechellia* Taiwan vs *D. melanogaster* Taiwan (NOISeq only)
- *D. sechellia* Japan vs *D. simulans* Japan
- *D. sechellia* Taiwan vs *D. sechellia* Japan

The first two, in each sex, are the paper's four comparisons. The third is a
within-species population comparison that the paper's 231-gene set does not use.

## Method

Counts come from featureCounts, not the paper's Cufflinks/FPKM workflow. Both
NOISeq and DESeq2 results are corrected for gene length. See
[the detailed analysis report](../docs/analysis-report.md) for the numbers and their limits.

## Output locations

- `qc/`: FastQC and MultiQC read-quality reports.
- `counts/`: ortholog count matrix (Dmel, Dsec, Dsim) and gene lengths.
- `differential/`: six NOISeq and two DESeq2 result tables.
- `step8/`: summary, overlap and enrichment tables, and run reports.
- `figures/`: Step 8 plots as PDF and PNG.
- `archive/`: earlier versions, not used in the report
  ([details](archive/README.md)).

Everything in `results/` is versioned; raw FASTQ, reference indexes, and large
alignment intermediates are not in Git.
