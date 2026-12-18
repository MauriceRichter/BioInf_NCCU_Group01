# Results

## Analysis scope

The reported Step 7 analyses compare *D. sechellia* Japan with *D. simulans*
Japan and compare *D. sechellia* Taiwan with *D. sechellia* Japan. The
*D. melanogaster* series is present in the metadata and its counts were
produced, but it was not included in the Step 6 merge command used for these
reported results.

## Method and comparison limits

The project reports both NOISeq and DESeq2 results. It uses featureCounts
integer counts rather than reproducing the paper's Cufflinks/FPKM workflow.
The Taiwan-versus-Japan contrast is a within-species population comparison,
not the species contrast used to define the paper's four-way intersection.
See [the final report](../FINAL_README.md) for the numerical summary and
comparison caveats.

## Output locations

- `qc/`: FastQC and MultiQC read-quality reports.
- `counts/`: gene-level counts and ortholog merge output.
- `differential/`: four NOISeq and two DESeq2 result tables.
- `figures/`: tracked Step 8 PDF/PNG plots; the four family heatmaps are
  provisional until refreshed with the stricter symbol matching in
  `code/s8_heatmaps.R`.
- `step8/`: Step 8 summary, heatmap metadata, and run reports; enrichment and
  paper-gene overlap tables are produced only when annotation/list inputs are
  supplied.

Step 6 produced 10,022 complete ortholog rows and excluded 13 incomplete
orthologs in the reported server run. Step 7 produced four NOISeq tables and
two DESeq2 tables; Step 8's plots and summary tables were generated on the
server and are tracked in this repository. The shared
[final report](../FINAL_README.md) links the numerical summaries and describes
the comparison limits. The `results/` contents are intended to remain
versioned; raw FASTQ, reference indexes, and large alignment intermediates are
excluded from Git.

The reported 231 differing genes and chemosensory-gene enrichment are
benchmarks from the paper, not expected or guaranteed results. Do not treat
example or placeholder output as analysis results.
