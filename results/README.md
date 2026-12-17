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

The reported 231 differing genes and chemosensory-gene enrichment are
benchmarks from the paper, not expected or guaranteed results. Do not treat
example or placeholder output as analysis results.
