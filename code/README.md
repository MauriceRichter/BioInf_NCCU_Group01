# Code and analysis

## 1. Data preparation

[`s1_s2_prepare_data.py`](./s1_s2_prepare_data.py) covers Steps 1–2: it
downloads each run's `.sra` archive, converts paired-end runs to gzipped
FASTQ with `fasterq-dump`, and runs FastQC. It uses only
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
python3 code/s1_s2_prepare_data.py --dry-run
python3 code/s1_s2_prepare_data.py --threads 8 --work-dir /tmp/fasterq
```

If Python reports `CERTIFICATE_VERIFY_FAILED`, set the CA bundle, e.g.
`SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt` (Linux) or
`SSL_CERT_FILE=/etc/ssl/cert.pem` (macOS).

Run long downloads inside `tmux` or `nohup`. On a JupyterHub server, an idle
server may be stopped, which ends every process in it.

## Running the 20-run download

The sample sheet contains all 20 runs across the three GEO series.
Each row is one SRA run, and the script downloads and processes them
sequentially. Before starting on the server:

1. Change to the repository root and check free space. The compressed FASTQ
   files are expected to total about 120 GB; SRA archives and temporary
   extraction files need additional space. `fasterq-dump` can require
   substantial temporary space (potentially around 17 times the archive size
   for the run being extracted).
2. Ensure `prefetch`, `fasterq-dump`, and `fastqc` are installed and on `PATH`.
   Check with `command -v prefetch fasterq-dump fastqc`.
3. Preview the sample sheet and planned commands:

   ```sh
   python3 code/s1_s2_prepare_data.py --dry-run
   ```

   It should report **20 paired-end runs**.
4. Start the download:

   ```sh
   python3 code/s1_s2_prepare_data.py --threads 4
   ```

If you still need to put the project on the server, clone the branch that
contains the current sample sheet (`Maurice_Dev`):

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
python3 code/s1_s2_prepare_data.py --dry-run
python3 code/s1_s2_prepare_data.py --threads 4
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

[`s4_s5_align_and_count.py`](./s4_s5_align_and_count.py) aligns every run to
its own species with HISAT2, sorts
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

## Step 6: Merge ortholog counts

[`s6_merge_orthologs.py`](./s6_merge_orthologs.py) joins the species count
matrices using the `#gene,Dmel,Dsec,Dsim` columns in the instructor's
ortholog table. It accepts the Step 4–5 matrix format (`gene_id`, `length`,
then run columns) and checks its run accessions against the sample sheet.

Run from the project root after Step 5. Dsec and Dsim count tables are
required; the Dmel table is optional, even though Dmel samples are present in
the sample sheet:

```sh
pixi run python code/s6_merge_orthologs.py \
  --dsec-counts data/processed/pipeline/counts/dsec_counts.tsv \
  --dsim-counts data/processed/pipeline/counts/dsim_counts.tsv \
  --orthologs data/reference/all_3spe-exist+noDup_paper1.csv
```

Add `--dmel-counts data/processed/pipeline/counts/dmel_counts.tsv` to include
Dmel columns in the merged matrix. The instructor's ortholog CSV is not
currently in the repository; place that file at the path above or pass its
actual path with `--orthologs`.

The output is `results/counts/ortholog_counts.tsv`; excluded ortholog IDs and
reasons go to `results/counts/ortholog_counts_excluded.tsv`. Missing gene IDs
are excluded, not treated as zero counts. Gene lengths for each species go to
`results/counts/ortholog_counts_lengths.tsv`.

## Step 7: Differential expression

[`s7_differential_expression.R`](./s7_differential_expression.R) runs NOISeq
and DESeq2 for Dsec Japan vs Dsim Japan and Dsec Taiwan vs Dsec Japan. If the
merged matrix has Dmel columns, NOISeq also compares Dsec Taiwan vs Dmel Taiwan
(see [Adding Dmel](#adding-dmel-steps-68)); DESeq2 ignores Dmel.

Run from the project root after Step 6:

```sh
pixi run Rscript code/s7_differential_expression.R
```

This uses raw counts. About half of the orthologs have a different annotated
length in Dsec and Dsim, and a longer gene collects more reads at the same
expression level. To correct for this, pass the lengths from Step 6:

```sh
pixi run Rscript code/s7_differential_expression.R \
  --lengths results/counts/ortholog_counts_lengths.tsv
```

For NOISeq, each sample is divided by its own species' gene lengths (reads per
kilobase) before upper-quartile normalization. DESeq2 needs integer counts, so
it receives the lengths separately (`avgTxLength`) and combines them with
sequencing depth. Results go to `results/differential/length_corrected/`, so
the raw-count results are kept.

The Pixi environment specifies the Bioconductor packages NOISeq and DESeq2.
The sample sheet must contain the correct `library_id` values. Step 7 sums
technical lanes by `library_id` for DESeq2; its shared-effects model assumes
no sex-by-group interaction and has few independent libraries. Interpret
results cautiously. NOISeq results are exploratory count-based analyses, not
a reproduction of the paper's Cufflinks-FPKM analysis.

Results and the R session record are written under `results/differential/`;
see the [output notes](../results/differential/README.md).

## Step 8: Interpretation

[`s8_interpret_results.R`](./s8_interpret_results.R) summarizes the Step 7
outputs, creates presentation-ready PDF and PNG figures, compares male/female
NOISeq gene-set overlaps in Venn-style panels, and makes NOISeq M-D and DESeq2
volcano plots. Its plot types are original, analogous visualizations; they do
not copy the paper's figure artwork. The paper's Figure 1 uses four
species-by-sex contrasts, while this project currently tests Dsec Japan vs
Dsim Japan and Dsec Taiwan vs Dsec Japan, so the plotted sets are not directly
equivalent to the paper's 231-gene intersection ([Shiao et al., 2015,
Fig. 1](https://doi.org/10.1093/gbe/evv183)).

Run from the repository root after Step 7:

```sh
pixi run Rscript code/s8_interpret_results.R
```

By default, summary tables and a report go to `results/step8/`; figures go to
`results/figures/` in both PDF and PNG formats. The report always records the
published paper benchmark (147 up + 84 down = 231) and clearly states the
scope limitation. To test gene-ID overlap with the paper's set, provide a TSV
with an `ortholog_id` column from its supplementary gene list:

```sh
pixi run Rscript code/s8_interpret_results.R \
  --paper-genes data/reference/paper_table_S11_orthologs.tsv
```

Chemosensory enrichment asks whether smell and taste genes are over-represented
among the significant genes. It needs a gene list,
`data/metadata/chemosensory_orthologs.tsv` (202 genes in six families: Obp, Or,
Gr, Ir, CheA/B, Csp), which [`make_chemosensory_list.py`](./make_chemosensory_list.py)
builds from the ortholog table. The family sizes match the paper exactly.

```sh
pixi run python code/make_chemosensory_list.py
pixi run Rscript code/s8_interpret_results.R \
  --chemosensory-list data/metadata/chemosensory_orthologs.tsv
```

Step 8 runs one-sided Fisher exact tests against all tested orthologs, with BH
adjustment. `step8_chemosensory_enrichment.tsv` covers each comparison. With Dmel
results, `step8_four_way_enrichment.tsv` (and figure) covers the genes significant
in all four comparisons; BH there is applied within each gene set.

If no chemosensory list is supplied, plotting and summary still run, and the
report explicitly says enrichment was skipped. NOISeq uses probability
`>= 0.95`; DESeq2 uses adjusted `p < 0.05` by default. These thresholds and
the different analysis scopes are shown in the report and summary table;
DESeq2's adjusted-p threshold is not equivalent to the paper's NOISeq
probability threshold.

### Adding Dmel (Steps 6–8)

The paper's 231 genes are significant in four comparisons: Dsec vs Dmel (Taiwan
samples) and Dsec vs Dsim (Japan samples), each in males and females. To run all
four:

```sh
pixi run python code/s6_merge_orthologs.py \
  --dsec-counts data/processed/pipeline/counts/dsec_counts.tsv \
  --dsim-counts data/processed/pipeline/counts/dsim_counts.tsv \
  --dmel-counts data/processed/pipeline/counts/dmel_counts.tsv \
  --orthologs data/reference/all_3spe-exist+noDup_paper1.csv \
  --output results/counts/ortholog_counts_with_dmel.tsv
pixi run Rscript code/s7_differential_expression.R \
  --counts results/counts/ortholog_counts_with_dmel.tsv \
  --lengths results/counts/ortholog_counts_with_dmel_lengths.tsv \
  --out-dir results/differential/with_dmel
pixi run Rscript code/s8_interpret_results.R \
  --counts results/counts/ortholog_counts_with_dmel.tsv \
  --differential-dir results/differential/with_dmel \
  --chemosensory-list data/metadata/chemosensory_orthologs.tsv \
  --out-dir results/step8/with_dmel --figures-dir results/figures/with_dmel
pixi run Rscript code/s8_heatmaps.R \
  --counts results/counts/ortholog_counts_with_dmel.tsv \
  --lengths results/counts/ortholog_counts_with_dmel_lengths.tsv \
  --out-dir results/step8/with_dmel --figures-dir results/figures/with_dmel
```

Dmel has one lane per sex, so Step 7 draws three artificial lanes from it with a
fixed random seed, as the paper did with NOISeq-sim. Step 8 then writes
`step8_four_way_genes.tsv` and the figure `step8_four_way_overlap`.

### Paper-style expression heatmaps

[`s8_heatmaps.R`](./s8_heatmaps.R) creates rank-based expression heatmaps for
the Obp, Or, Ir, and Gr families, plus a separate heatmap of the most variable
orthologs. It sums lanes belonging to the same `library_id`, calculates CPM,
and ranks genes within each family for every library, following the paper's
rank-heatmap idea. It writes PDF and PNG files to `results/figures/` and a
sample/normalization report to `results/step8/`.

Run it after Step 6:

```sh
pixi run Rscript code/s8_heatmaps.R
```

Family names are inferred only from standard symbol patterns: `Obp`, `Ir`,
and `Gr` followed by a number and letter, or `Or` followed by a number and
letter / `Orco`. This avoids treating unrelated symbols such as `orb` or
`grass` as chemosensory genes. Other names are excluded from family panels.
For nonstandard IDs or a verified mapping, provide a curated file with
`ortholog_id` and `family` columns; `gene_name` is optional:

```sh
pixi run Rscript code/s8_heatmaps.R \
  --annotations data/metadata/chemosensory_orthologs.tsv
```

The existing Step 6 command used only Dsec and Dsim count files, so those
heatmaps will omit Dmel. To include the paper's Dmel groups, rebuild the
ortholog matrix with the Dmel count table as well, then rerun the heatmap
script:

```sh
pixi run python code/s6_merge_orthologs.py \
  --dsec-counts data/processed/pipeline/counts/dsec_counts.tsv \
  --dsim-counts data/processed/pipeline/counts/dsim_counts.tsv \
  --dmel-counts data/processed/pipeline/counts/dmel_counts.tsv \
  --orthologs data/reference/all_3spe-exist+noDup_paper1.csv
pixi run Rscript code/s8_heatmaps.R
```

For length-corrected figures, use the corrected Step 7 results and pass the
gene lengths to the heatmaps, which then rank genes by TPM instead of CPM:

```sh
pixi run Rscript code/s8_interpret_results.R \
  --differential-dir results/differential/length_corrected \
  --out-dir results/step8/length_corrected \
  --figures-dir results/figures/length_corrected
pixi run Rscript code/s8_heatmaps.R \
  --lengths results/counts/ortholog_counts_lengths.tsv \
  --out-dir results/step8/length_corrected \
  --figures-dir results/figures/length_corrected
```

DESeq2 panels are left out when the Step 7 directory has no DESeq2 results.

These are analogous plots, not an exact reproduction: this project uses
featureCounts-derived CPM and does not calculate the paper's pvclust AU/BP
bootstrap support. The whole-transcriptome-style panel contains only the top
variable orthologs in the one-to-one merged matrix. The currently committed
family heatmaps predate the stricter symbol matching above; rerun the command
to refresh the plots, manifest, and report before using the family panels.

## Analysis steps

1. **Data preparation:** Download and convert SRA runs, then run FastQC using
   [`s1_s2_prepare_data.py`](./s1_s2_prepare_data.py).
2. Reference preparation and alignment/counting are performed by the scripts
   for Steps 3–5.
3. Merge species-specific counts with [`s6_merge_orthologs.py`](./s6_merge_orthologs.py).
4. Run differential expression with [`s7_differential_expression.R`](./s7_differential_expression.R).
5. Summarize, visualize, and optionally test chemosensory enrichment with
   [`s8_interpret_results.R`](./s8_interpret_results.R).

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
python3 code/s1_s2_prepare_data.py --dry-run
python3 code/s1_s2_prepare_data.py --threads 4
```
