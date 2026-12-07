# Code and analysis

Keep scripts and notebooks for the analysis here. The stages below are
planned, not yet implemented or run.

## Analysis steps

1. Download FASTQ reads from the GEO/SRA series listed in the root README and
   record sample metadata.
2. Check read quality and document any preprocessing.
3. Quantify gene-level expression using species-appropriate references and
   annotations.
4. Match orthologs with the instructor-provided
   `all_3spe-exist+noDup_paper1.csv`.
5. Test the specified contrasts with DESeq2 using unnormalised gene-level
   counts.
6. Compare the results with the paper and document methods and thresholds.

See [the analysis plan](../docs/analysis-plan.md) for comparison scope and
decisions that must be resolved before implementing the analysis.

## Packages and tools

| Role | Paper / initial proposal | Planned project use |
| --- | --- | --- |
| Download | SRA Toolkit | SRA Toolkit |
| Read QC | FastQC | FastQC; summarize reports with MultiQC |
| Read mapping | TopHat2 (HISAT2 shown as an alternative) | Updated reference-based quantification method; select and document before analysis |
| Expression quantification | Cufflinks / StringTie | Produce gene-level counts suitable for DESeq2; select and document method |
| Differential expression | NOISeq (`q >= 0.95`) | **DESeq2** |
| Expression-pattern clustering | pvclust | Reproduce only if needed; document the selected method |

Record exact software versions, commands, and parameters when selected. The
DESeq2 design and contrasts must be based on verified sample metadata and
replicate structure; do not treat NOISeq's q-value threshold as directly
equivalent to a DESeq2 threshold.

## Reproducible commands

Add the exact commands here once the scripts and input files are available.
Do not use a placeholder command as though it successfully runs the analysis.
