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

## Reference genomes

`s3_download_reference.py` downloads the FlyBase releases used by the paper
(*D. melanogaster* r5.48, *D. sechellia* r1.3, *D. simulans* r1.3): the
whole-genome FASTA and the GFF annotation of each species, about 330 MB in
total. The instructor's ortholog table uses gene IDs from these releases.

```sh
python3 code/s3_download_reference.py --dry-run
python3 code/s3_download_reference.py
```

- Files go to `data/reference/<species>/` and are not committed.
- The source URL, size and MD5 of every file are written to
  `data/reference/SOURCES.tsv`, which is committed. FlyBase publishes MD5
  sums only for *D. sechellia*; those files are checked against them.
- The old host `ftp.flybase.net` refuses connections, so the script uses the
  `s3ftp.flybase.org` mirror.
- FlyBase provides GFF, not GTF, for these releases; `s3_prepare_reference.py`
  (next section) converts them.

## Prepare references: GTF and HISAT2 index (step 3)

`s3_prepare_reference.py` turns the downloaded files into what alignment and
counting need, in each `data/reference/<species>/` folder: `<species>.gtf`,
an uncompressed `<species>.fa` and a HISAT2 index in `hisat2/`. Building all
three indexes takes a few minutes on the Mac.

```sh
pixi run python code/s3_prepare_reference.py --dry-run
pixi run python code/s3_prepare_reference.py --threads 8
```

- The GTF is written by our own converter, not `gffread`. In these old FlyBase
  files an exon line often comes before the transcript line naming its gene,
  and `gffread` then uses the transcript ID (FBtr) as `gene_id` for about
  4,800 *D. sechellia* transcripts. The converter links every exon to its
  FBgn gene; exons shared by several transcripts are written once per
  transcript.
- It stops if any annotated sequence name is missing from the FASTA, since
  counts on such genes would silently be zero.
- Gene, transcript and exon totals per species go to
  `data/reference/ANNOTATION_SUMMARY.tsv`, which is committed.
- Rerunning skips finished outputs; `--force` rebuilds them.

## Align and count (steps 4-5)

`s4_s5_align_and_count.py` aligns every run to its own species with HISAT2, sorts
the alignments with samtools and counts read pairs per gene with
featureCounts. Each run (lane) is counted separately; lanes are not merged.
`--out-dir` keeps one data set's BAM files, QC and counts together, so the
test data and the full data never mix.

```sh
# 1. align, then measure strandedness (featureCounts with -s 0, 1 and 2)
pixi run python code/s4_s5_align_and_count.py --raw-dir data/test/raw \
    --out-dir data/test/pipeline --threads 8 --strand-test
# 2. count with the value the test reported
pixi run python code/s4_s5_align_and_count.py --raw-dir data/test/raw \
    --out-dir data/test/pipeline --threads 8 --strandedness 0
```

For the full data on the AUP server, omit `--raw-dir` and `--out-dir`
(defaults: `data/raw` and `data/processed/pipeline`).

| Output under `--out-dir` | Content |
| --- | --- |
| `bam/<run>.bam` | coordinate-sorted alignments |
| `qc/alignment_summary.tsv` | read pairs and HISAT2 overall alignment rate per run |
| `qc/strandedness.tsv` | assigned fragments for `-s 0/1/2` and the verdict |
| `counts/<species>_counts.tsv` | `gene_id`, `length`, one column of read-pair counts per run |
| `counts/<species>.featureCounts.txt.summary` | why fragments were or were not assigned |

- featureCounts settings: `-p --countReadPairs -t exon -g gene_id`;
  multi-mapping and ambiguous fragments are not counted (the defaults).
- A BAM is written as `<run>.bam.partial` and renamed only after
  `samtools quickcheck` passes; rerunning skips runs that already have a BAM.
- On the test data all three species are unstranded: `-s 1` and `-s 2` each
  assign about half of `-s 0`. Use `--strandedness 0`.

## Small test data

`make_test_data.py` asks NCBI SRA for only the first 100,000 read pairs of
every run (`fastq-dump -X`), so the pipeline can be developed and
demonstrated on a laptop. The test set has the same runs, lanes and file names
as `data/raw/`, in `data/test/raw/` (about 370 MB, not committed). All 20 runs
take about 2.5 minutes with the default four parallel downloads.

```sh
pixi run python code/make_test_data.py --dry-run
pixi run python code/make_test_data.py         # all 20 runs, 100,000 pairs each
pixi run python code/make_test_data.py --reads 20000 --runs SRR1952772 SRR1973492
```

- Needs `fastq-dump` from SRA Toolkit, which the pixi environment provides.
- Failed downloads are retried (5 attempts per run). Files are moved into
  place only after both mates are complete and their read names match.
- Rerunning skips runs that are already there; `--force` remakes them.
- The first reads of a run are not a random sample: use the test set to check
  that the steps run, not for biological conclusions.

## Later analysis steps

Keep additional scripts and notebooks in this folder. Steps 6-8 (merging
orthologs, differential expression, enrichment) are planned, not yet
implemented.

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
