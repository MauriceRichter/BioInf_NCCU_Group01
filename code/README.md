# Code and analysis

## 1. Data preparation

`prepare_data.py` downloads SRA run accessions with `prefetch`, converts
paired-end runs to gzipped FASTQ with `fasterq-dump`, and runs FastQC. It uses
only Python's standard library; SRA Toolkit and FastQC must be installed and
available on `PATH`.

Before running it:

1. Fill `data/metadata/sample_sheet_template.csv` with one row per SRA run.
   The required columns for this step are `run_accession`, `geo_series`, and
   `library_layout`. Use the run accessions (SRR/ERR/DRR), not the GEO series
   accessions. Set the layout to `PAIRED` or `PAIRED-END`.
2. Check that the host has enough free disk space. The
   [SRA Toolkit guidance](https://github.com/ncbi/sra-tools/wiki/08.-prefetch-and-fasterq-dump)
   notes that FASTQ extraction needs substantial temporary space (potentially
   around 17 times the SRA archive size at peak).
3. Optionally preview the commands:

   ```sh
   python3 code/prepare_data.py --dry-run
   ```

4. Run the preparation:

   ```sh
   python3 code/prepare_data.py --threads 4
   ```

The script stores SRA downloads in `data/sra/`, compressed read pairs in
`data/raw/`, and FastQC reports in `results/qc/fastqc/`. It resumes completed
downloads/conversions by reusing existing SRA or FASTQ files. If only one
FASTQ mate exists, it stops with an error instead of silently continuing.
Running the script again skips runs with both FASTQ mates and existing FastQC
reports.

The sample-sheet template currently has no run accessions. These must be
copied from the GEO/SRA run metadata before the script can run; this project
does not guess or fabricate them.

## Later analysis steps

Keep additional scripts and notebooks in this folder. The later stages are
planned, not yet implemented or run.

## Analysis steps

1. **Data preparation:** Download and convert SRA runs, then run FastQC using
   `prepare_data.py`.
2. Quantify gene-level expression using species-appropriate references and
   annotations.
3. Match orthologs with the instructor-provided
   `all_3spe-exist+noDup_paper1.csv`.
4. Test the specified contrasts with DESeq2 using unnormalised gene-level
   counts.
5. Compare the results with the paper and document methods and thresholds.

See [the analysis plan](../docs/analysis-plan.md) for comparison scope and
decisions that must be resolved before implementing the analysis.

## Packages and tools

| Role | Paper / initial proposal | Planned project use |
| --- | --- | --- |
| Download | SRA Toolkit | SRA Toolkit (`prefetch`, `fasterq-dump`) |
| Read QC | FastQC | FastQC |
| Read mapping | TopHat2 (HISAT2 shown as an alternative) | Updated reference-based quantification method; select and document before analysis |
| Expression quantification | Cufflinks / StringTie | Produce gene-level counts suitable for DESeq2; select and document method |
| Differential expression | NOISeq (`q >= 0.95`) | **DESeq2** |
| Expression-pattern clustering | pvclust | Reproduce only if needed; document the selected method |

Record exact software versions, commands, and parameters when selected. The
DESeq2 design and contrasts must be based on verified sample metadata and
replicate structure; do not treat NOISeq's q-value threshold as directly
equivalent to a DESeq2 threshold.

## Reproducible commands

Run the data-preparation script from the repository root after filling the
sample sheet:

```sh
python3 code/prepare_data.py --dry-run
python3 code/prepare_data.py --threads 4
```
