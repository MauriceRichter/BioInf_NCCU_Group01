# Code and analysis

## 1. Data preparation

`prepare_data.py` downloads SRA run accessions with `prefetch`, converts
paired-end runs to gzipped FASTQ with `fasterq-dump`, and runs FastQC. It uses
only Python's standard library; SRA Toolkit and FastQC must be installed and
available on `PATH`.

## Running the 18-run download

The sample sheet already contains all 18 runs (six from each GEO series).
Each row is one SRA run, and the script downloads and processes them
sequentially. Before starting on the server:

1. Change to the repository root and check free space. The compressed FASTQ
   files are expected to total about 100 GB; SRA archives and temporary
   extraction files need additional space. `fasterq-dump` can require
   substantial temporary space (potentially around 17 times the archive size
   for the run being extracted).
2. Ensure `prefetch`, `fasterq-dump`, and `fastqc` are installed and on `PATH`.
   Check with `command -v prefetch fasterq-dump fastqc`.
3. Preview the sample sheet and planned commands:

   ```sh
   python3 code/prepare_data.py --dry-run
   ```

   It should report **18 paired-end runs**.
4. Start the download:

   ```sh
   python3 code/prepare_data.py --threads 4
   ```

If you still need to put the project on the server, clone the branch that
contains the 18-run sample sheet (`Maurice_Dev`):

```sh
git clone --branch Maurice_Dev https://github.com/MauriceRichter/BioInf_NCCU_Group01.git
cd BioInf_NCCU_Group01
```

If it is already checked out, update it like this:

```sh
cd /path/to/BioInf_NCCU_Group01
git switch Maurice_Dev
git pull
```

Then, from the repository root:

```sh
df -h .
command -v prefetch fasterq-dump fastqc
python3 code/prepare_data.py --dry-run
python3 code/prepare_data.py --threads 4
```

The download can take a long time. Use the server's recommended job scheduler
if it has one; otherwise, run it inside a persistent terminal session such as
`tmux` so it continues if the SSH connection drops.

The script stores SRA downloads in `data/sra/`, compressed read pairs in
`data/raw/`, and FastQC reports in `results/qc/fastqc/`. It resumes completed
downloads/conversions by reusing existing SRA or FASTQ files. If only one
FASTQ mate exists, it stops with an error instead of silently continuing.
Running the script again skips runs with both FASTQ mates and existing FastQC
reports.

## Later analysis steps

Keep additional scripts and notebooks in this folder. The later stages are
planned, not yet implemented or run.

## Step 6: Merge ortholog counts

`merge_ortholog_counts.py` joins the per-species featureCounts TSV files using
the `#gene,Dmel,Dsec,Dsim` columns in the instructor ortholog CSV. It uses
`run_accession` and `species` from the sample sheet to identify and order the
count columns. FeatureCounts sample columns must contain their run accession
(usually in the BAM filename).

Run it from the project root once all three count tables and the complete
sample sheet are available:

```sh
python3 code/merge_ortholog_counts.py \
  --dmel-counts results/counts/Dmel_counts.tsv \
  --dsec-counts results/counts/Dsec_counts.tsv \
  --dsim-counts results/counts/Dsim_counts.tsv \
  --orthologs data/reference/all_3spe-exist+noDup_paper1.csv
```

The merged raw integer matrix is written to
`results/counts/ortholog_counts.tsv` (one ortholog per row and one run per
sample column). Orthologs with a blank species ID or a species gene ID absent
from its count table are excluded rather than assigned a false zero; their
IDs and reasons are written to `results/counts/ortholog_counts_excluded.tsv`.
The script requires the sample sheet to contain samples from Dmel, Dsec, and
Dsim, and verifies that the featureCounts sample columns match it exactly.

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
