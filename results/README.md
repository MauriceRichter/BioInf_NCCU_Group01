# Results

## Reproduction scope

Reproduce the antennal gene-expression comparisons from Shiao et al. as far as
the assignment data allow. The current datasets cover *D. sechellia* from
Taiwan and Japan and *D. simulans* from Japan; the *D. melanogaster* series
mentioned in the presentation is outside the current assignment scope.

## Improvement over the paper's workflow

Use DESeq2 instead of NOISeq for differential-expression testing. Document
the selected references, quantification method, sample design, and statistical
thresholds so the updated results can be compared fairly with the paper.

## Planned outputs

- `qc/`: read and mapping quality summaries.
- `counts/`: gene-level counts and provenance.
- `differential/`: DESeq2 tables and contrast summaries.
- `figures/`: plots for the report and presentation.
- `step8/`: Step 8 summary, optional enrichment results, paper-gene overlap,
  and run report.

Step 6 produced 10,022 complete ortholog rows and excluded 13 incomplete
orthologs in the reported server run. Step 7 produced four NOISeq tables and
two DESeq2 tables; Step 8's plots and summary tables were also generated on
the server. The exact differential-expression totals are in
`step8/step8_de_summary.tsv`; generated results are excluded from Git, so the
server's result directory is the source of those run-specific values.

The reported 231 differing genes and chemosensory-gene enrichment are
benchmarks from the paper, not expected or guaranteed results. Do not treat
example or placeholder output as analysis results.
