# Code and analysis

## 1. Data preparation

`prepare_data.py` downloads each run's `.sra` archive, converts paired-end
runs to gzipped FASTQ with `fasterq-dump`, and runs FastQC. It uses only
Python's standard library; SRA Toolkit and FastQC must be installed and
available on `PATH`.

- **Download source:** by default the archive is fetched with `prefetch`.
  `--source aws` instead downloads it with `curl` from NCBI's public AWS mirror
  of SRA (`https://sra-pub-run-odp.s3.amazonaws.com/sra/<run>/<run>`; same
  data, no account needed) and falls back to `prefetch` if that fails.
- **Compression:** if `pigz` is on `PATH`, FASTQ files are compressed with
  `pigz --processes <threads>`; otherwise with Python's single-threaded gzip.
  On the AUP server install it with
  `pixi global install --channel https://prefix.dev/conda-forge pigz`.

- **Scratch folder:** `fasterq-dump` writes temporary and uncompressed files
  (about 30-40 GB per run) to `data/processed/fasterq_tmp/` by default.
  `--work-dir /tmp/fasterq` puts them on the server's local disk instead; only
  the final `.fastq.gz` files are written to `data/raw/`. On the AUP server
  the home folder is network storage (NAS): with three conversions at once,
  `top` showed the CPU about 84% idle and 16% waiting for disk, so running
  several copies in parallel did not help. `/tmp` is shared and had about
  165 GB free, so use it for one run at a time.

Timing on the AUP server (file timestamps, December 2026): downloading one
`.sra` archive took 4-5 minutes with either `prefetch` or the AWS mirror, so
download was not the bottleneck. Conversion plus compression took 36-77
minutes per run with Python gzip and 4 threads, and 23-26 minutes with pigz
and 8 threads.

```sh
python3 code/prepare_data.py --dry-run
python3 code/prepare_data.py --threads 8 --work-dir /tmp/fasterq
```

## Alternative: download from ENA

On the AUP server a 10 MB test from ENA ran at about 0.47 MB/s versus 3.7
MB/s from the AWS mirror, and ENA's metadata API returned HTTP 500 errors
during testing. Keep it as a backup.

`download_ena.py` downloads the ready-made `.fastq.gz` files that ENA serves
for the same SRA runs, checks each file's size and MD5 against ENA, and writes
the same file names to `data/raw/`. It skips `prefetch`, `fasterq-dump` and
recompression, downloads several files at once, and resumes interrupted
downloads from `.partial` files. It uses only Python's standard library and
does not run FastQC (QC is a separate step).

The sample sheet now lists 20 runs: the 18 assignment runs and the two
*D. melanogaster* runs of GSE99545. Files already in `data/raw/`, including
those made by `prepare_data.py`, are skipped.

```sh
python3 code/download_ena.py --dry-run            # list what is missing
python3 code/download_ena.py --jobs 4             # download all missing runs
python3 code/download_ena.py --runs SRR1952776 SRR1952777   # only these runs
```

Rerun the same command after an interruption; it resumes. `--verify-existing`
also checks MD5 of files already present. Files recompressed by
`prepare_data.py` never match ENA's MD5 and are reported, not deleted.

If Python reports `CERTIFICATE_VERIFY_FAILED`, set the CA bundle, e.g.
`SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt` (Linux) or
`SSL_CERT_FILE=/etc/ssl/cert.pem` (macOS).

Run long downloads inside `tmux` or `nohup`. On a JupyterHub server, an idle
server may be stopped, which ends every process in it.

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
