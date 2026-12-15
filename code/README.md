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

## Step 6: Merge ortholog counts

[`03_merge_orthologs.py`](./03_merge_orthologs.py) joins the per-species
featureCounts TSV files using
the `#gene,Dmel,Dsec,Dsim` columns in the instructor ortholog CSV. It uses
`run_accession` and `species` from the sample sheet to identify and order the
count columns. It accepts both the native featureCounts format and the
Step 4–5 matrix format (`gene_id`, `length`, then run columns).

Run it from the project root once the Dsec and Dsim count tables and matching
sample sheet are available. A Dmel count table can be added optionally, but
is not required for the selected 18-run project scope:

```sh
python3 code/03_merge_orthologs.py \
  --dsec-counts data/processed/pipeline/counts/dsec_counts.tsv \
  --dsim-counts data/processed/pipeline/counts/dsim_counts.tsv \
  --orthologs data/reference/all_3spe-exist+noDup_paper1.csv
```

For a dataset that includes Dmel samples, also pass
`--dmel-counts data/processed/pipeline/counts/dmel_counts.tsv`.

The merged raw integer matrix is written to
`results/counts/ortholog_counts.tsv` (one ortholog per row and one run per
sample column). Orthologs with a blank species ID or a species gene ID absent
from its count table are excluded rather than assigned a false zero; their
IDs and reasons are written to `results/counts/ortholog_counts_excluded.tsv`.
The script requires Dsec and Dsim samples and verifies that the count columns
match the sample sheet exactly for every included species.

## Step 7: Differential expression

[`04_differential_expression.R`](./04_differential_expression.R) runs the two
project comparisons using both NOISeq and DESeq2. The project scope excludes
Dmel from these comparisons: Dsec Japan vs Dsim Japan, and Dsec Taiwan vs
Dsec Japan.

The R environment must have the Bioconductor packages
[NOISeq](https://bioconductor.org/packages/NOISeq/) and
[DESeq2](https://bioconductor.org/packages/DESeq2/) installed.

Run from the repository root after Step 6 and after `library_id` has been
verified in the sample sheet:

```sh
Rscript code/04_differential_expression.R
```

By default this writes four sex-specific exploratory NOISeq tables (technical
lanes, `uqua` normalization, `lc = 0`) and two DESeq2 tables. For DESeq2,
counts from runs sharing a `library_id` are summed first; one additive model
(`~ sex + population + species`) estimates shared effects across sexes. This
assumes those effects do not differ by sex. The library-level sample count is
small, so interpret inferential results cautiously. DESeq2 tables retain all
orthologs and adjusted p-values without applying a significance cutoff.
NOISeq uses the documented probability threshold of 0.95 as an output flag;
these lane-based count results are exploratory and are not a reproduction of
the paper's Cufflinks-FPKM analysis.

Use `--method deseq2` or `--method noiseq` to run only one method. Results and
the R session record are written under `results/differential/`; see the
[differential-expression output notes](../results/differential/README.md).

## Analysis steps

1. **Data preparation:** Download and convert SRA runs, then run FastQC using
   [`prepare_data.py`](./prepare_data.py).
2. Reference preparation and alignment/counting are performed by the scripts
   for Steps 3–5.
3. Merge species-specific counts with [`03_merge_orthologs.py`](./03_merge_orthologs.py).
4. Run differential expression with [`04_differential_expression.R`](./04_differential_expression.R).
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
| Differential expression | NOISeq (`q >= 0.95`) | NOISeq exploratory analysis and DESeq2 |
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
