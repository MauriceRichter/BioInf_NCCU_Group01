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

- `qc/`: read and mapping quality summaries.
- `counts/`: gene-level counts and ortholog merge output.
- `differential/`: four NOISeq and two DESeq2 result tables.
- `figures/`: Step 8 PDF/PNG plots, including heatmaps after the heatmap script
  has been run on the server.
- `step8/`: Step 8 summary, optional enrichment results, paper-gene overlap,
  heatmap metadata, and run reports.

Step 6 produced 10,022 complete ortholog rows and excluded 13 incomplete
orthologs in the reported server run. Step 7 produced four NOISeq tables and
two DESeq2 tables; Step 8's plots and summary tables were also generated on
the server. The shared [final report](../FINAL_README.md) includes the
reported differential-expression totals and sex-overlap counts. Generated
result files are excluded from Git, so the server's `step8/` directory remains
the source of the detailed run outputs.

The reported 231 differing genes and chemosensory-gene enrichment are
benchmarks from the paper, not expected or guaranteed results. Do not treat
example or placeholder output as analysis results.
