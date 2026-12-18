# Analysis Pipeline Plan: Steps, Inputs/Outputs, NOISeq vs DESeq2 (draft, for yunyi and Codex to review together)

> English translation of `docs/pipeline-plan.md`. If the two differ, the Chinese version is authoritative.
>
> Written 2026-12-15 by Claude, for discussion between yunyi and Codex.
> For "confirmed facts", `AGENTS.md` is authoritative; this document contains **pipeline planning and recommendations**. Anything marked "Recommendation" or "To check" is not yet decided.
> The "For Codex" notes at the end of sections mark places where we'd like Codex to check carefully or offer a different view.

## 0. Goal in one sentence

Compare gene expression in *D. sechellia* (Dsec) antennae between Japanese
Dsec and Japanese *D. simulans* (Dsim), and between Taiwan and Japan Dsec.
Then check whether chemosensory genes (Obp, Or, Ir, Gr) are over-represented
among the differences and compare with the paper's 231 genes as a benchmark.

## 1. Current status (2026-12-15)

| Step | Status |
|---|---|
| 1 Download FASTQ | Completed on the AUP server for the selected 20-run sample sheet; raw reads remain server-side |
| 2 Quality control | FastQC and MultiQC reports are available under `results/qc/` |
| 3 Reference genome | FlyBase references were prepared for alignment and counting; large indexes/intermediates remain server-side |
| 4–5 | Alignment and featureCounts completed; per-species run outputs remain in the server data area |
| 6 | Completed: 10,022 complete Dsec/Dsim orthologs; 13 incomplete rows excluded; Dmel was not supplied to the reported merge |
| 7 | Completed: four NOISeq and two DESeq2 result tables are tracked under `results/differential/` |
| 8 | Summary tables and plots are tracked under `results/`; family heatmaps need regeneration after the stricter symbol-matching fix |
| Environment | The full pipeline was run on the AUP server with Pixi; see the tracked session information files |

## 2. Overall pipeline: inputs, outputs, and storage location for each step

| # | Step | Input | Output (location) | Tool | Language |
|---|---|---|---|---|---|
| 0 | Sample sheet | GEO / SRA | `data/metadata/sample_sheet_template.csv` | Written by hand | — |
| 1 | Download ✅ | Sample sheet | `data/raw/SRR*_1.fastq.gz`, `_2.fastq.gz` (40 files, ~120 GB for 20 runs) | prefetch, fasterq-dump | [`s1_s2_prepare_data.py`](../code/s1_s2_prepare_data.py) |
| 2 | Quality control | FASTQ | `results/qc/fastqc/*.html`, `results/qc/multiqc_report.html` | FastQC, MultiQC | [`s1_s2_prepare_data.py`](../code/s1_s2_prepare_data.py) |
| 3 | Reference genome | FlyBase releases | FASTA, GFF, GTF and HISAT2 indexes in `data/reference/<species>/` | [`s3_download_reference.py`](../code/s3_download_reference.py), [`s3_prepare_reference.py`](../code/s3_prepare_reference.py) | Python |
| 4 | Alignment | FASTQ + that species' index | `data/processed/pipeline/bam/SRR*.bam` (default; configurable); alignment summaries under `qc/` | HISAT2, samtools | [`s4_s5_align_and_count.py`](../code/s4_s5_align_and_count.py) |
| 5 | Counting | BAM + that species' GTF | `data/processed/pipeline/counts/<species>_counts.tsv` (`gene_id`, `length`, then run columns) | featureCounts | [`s4_s5_align_and_count.py`](../code/s4_s5_align_and_count.py) |
| 6 | Merging | Dsec/Dsim count tables + ortholog CSV + sample sheet (Dmel optional) | Count outputs (see [`results/counts/README.md`](../results/counts/README.md)) | [`s6_merge_orthologs.py`](../code/s6_merge_orthologs.py) | Python |
| 7 | Differential expression | Merged table + sample sheet | `results/differential/<method>_<comparison>.tsv` | [`s7_differential_expression.R`](../code/s7_differential_expression.R) | NOISeq + DESeq2 |
| 8 | Interpretation | Step 7 results + optional chemosensory ortholog list and paper gene list | Summary/enrichment tables in `results/step8/`; figures in `results/figures/` | [`s8_interpret_results.R`](../code/s8_interpret_results.R), [`s8_heatmaps.R`](../code/s8_heatmaps.R) | R |

Steps 3–5 are done once per species: each species' reads are aligned only to **its own** genome.

### What goes where

- **AUP only, not in git** (too large): `data/raw/`, genomes in `data/reference/`, `data/processed/` (BAMs etc.), `data/test/`.
- **In git**:
  - All code in `code/`.
  - `data/metadata/` and `data/reference/SOURCES.tsv`.
  - Small files in `results/`: count tables, DEG tables, figures.
  - Version and source records for every step.

  With the code and sample sheet, someone else can rerun everything — this is the "reproducibility" the report needs to cover.

### How the scripts fit together (recommendation)

- [`s1_s2_prepare_data.py`](../code/s1_s2_prepare_data.py) — Steps 1–2.
- [`make_test_data.py`](../code/make_test_data.py) — small test data.
- [`s3_download_reference.py`](../code/s3_download_reference.py) and
  [`s3_prepare_reference.py`](../code/s3_prepare_reference.py) — Step 3.
- [`s4_s5_align_and_count.py`](../code/s4_s5_align_and_count.py) — Steps 4–5.
- [`s6_merge_orthologs.py`](../code/s6_merge_orthologs.py) — Step 6.
- [`s7_differential_expression.R`](../code/s7_differential_expression.R) — Step 7.
- [`s8_interpret_results.R`](../code/s8_interpret_results.R) — Step 8.
- [`s8_heatmaps.R`](../code/s8_heatmaps.R) — Step 8 family-ranked and variable-ortholog heatmaps.

- **Each step reads only the files written by the previous step**: Python and R communicate through TSV tables and do not call each other directly.
- **Run every command inside the pixi environment** (`pixi run ...`) so the Mac and AUP use the same tool versions.
- **First get the pipeline working on the Mac with the small test data, then run the full data on AUP.**
- Once the pipeline gets more complex, we can switch to Snakemake: it can resume interrupted runs and call both Python and R. For now, shell scripts are enough.

## 3. Details and recommendations for each step

### Step 3: Reference genome

- [`s3_prepare_reference.py`](../code/s3_prepare_reference.py) converts the
  FlyBase GFF files to GTF and builds HISAT2 indexes. Its converter preserves
  FBgn gene IDs when exon records precede transcript records.
- The selected references are *D. melanogaster* r5.48, *D. sechellia* r1.3,
  and *D. simulans* r1.3; [`s3_download_reference.py`](../code/s3_download_reference.py)
  records sources and checksums.
- **To check**: chromosome names in the FASTA must match the first column of the GFF, otherwise counts will be 0.

### Step 4: Alignment (recommend HISAT2 instead of TopHat2)

- **Reasons**:
  - HISAT2 is the successor to TopHat2, from the same team, and much faster.
  - The paper's TopHat 2.0.6 can no longer be installed in that exact version, and TopHat2 also needs Python 2.
  - The "change" to HISAT2 can be explained in the report as part of the extension.
- Each run is paired-end: `hisat2 -x <index> -1 R1 -2 R2 | samtools sort -o SRR.bam`.
- Record each run's alignment rate (HISAT2 summary); the report will use it.

### Step 5: Counting (featureCounts)

- For paired-end data add `-p --countReadPairs`.
- [`s4_s5_align_and_count.py`](../code/s4_s5_align_and_count.py) tests strandedness
  by comparing assigned-fragment counts for `-s 0`, `-s 1`, and `-s 2`.
  The current small-data test supports unstranded counts (`--strandedness 0`).
- Count **per run (lane)** first; don't merge lanes early. NOISeq and DESeq2 handle lanes differently (see section 4).

### Step 6: Merging ortholog counts

- The 20-run sample sheet includes Dmel, but the selected project comparisons
  use Dsec and Dsim only. Merge the Dsec and Dsim count tables using their
  columns in the ortholog CSV (`#gene,Dmel,Dsec,Dsim`); the Dmel count table
  can be omitted or included.
- The merger excludes ortholog rows whose required Dsec/Dsim IDs are blank or
  absent from that species' count table, and records the reason. A zero count
  remains distinct from an absent gene ID.
- The merged matrix columns are run accessions, not metadata. Step 7 joins the
  sample sheet on `run_accession` to retrieve species, population, sex, and
  `library_id`.

### Step 8: Interpretation and visualization

- [`s8_interpret_results.R`](../code/s8_interpret_results.R) summarizes the
  Step 7 result tables, plots NOISeq M-D panels and DESeq2 volcano plots, and
  creates Venn-style male/female overlap panels for the project's NOISeq
  contrasts. These are analogous original plots, not copies of paper artwork.
- The paper reported 147 upregulated and 84 downregulated genes (231 total)
  intersecting four species-by-sex comparisons. Our project uses two different
  contrasts, including a Dsec population comparison, so its counts are not a
  direct reproduction of that 231-gene set.
- Chemosensory enrichment runs only when supplied a curated TSV mapping
  `ortholog_id` to `family` (`Obp`, `Or`, `Ir`, or `Gr`). It uses all tested
  Step 6 orthologs as background, one-sided Fisher exact tests, and BH
  adjustment. If the optional list is absent, the script reports that
  enrichment was skipped rather than inferring gene-family membership.
- A paper-gene TSV with `ortholog_id` can optionally be passed to calculate
  ID overlap with the supplementary gene set. Without that list, the script
  reports the published 231-gene benchmark and its scope caveat only.

## 4. Experimental design and NOISeq vs DESeq2

### 4.1 How many "independent samples" our data actually has

rep1–3 are three lanes of the same library, i.e. technical replicates. The number of independent biological samples (libraries) per sex is:

| Group | Biological samples (per sex) | Lanes per library |
|---|---|---|
| Dsec (Taiwan Tuson + Japan k-s10) | 2 | 3 |
| Dsim (Japan) | 1 | 3 |
| Dmel (Taiwan) | 1 | 1 |

### 4.2 The paper's comparisons (source in `AGENTS.md`)

- Males and females are compared **separately**, 4 comparisons in total: Dmel♂ vs Dsec♂, Dmel♀ vs Dsec♀, Dsim♂ vs Dsec♂, Dsim♀ vs Dsec♀.
- The 231 genes are those significant in **all** 4 comparisons.
- Thresholds: NOISeq q ≥ 0.95; FPKM ≥ 0.05 counts as "expressed".

So each comparison is really "2 Dsec libraries" vs "1 Dsim library" or "1 Dmel lane".

### 4.3 How the two methods differ

| | NOISeq | DESeq2 |
|---|---|---|
| Designed for | No or very few biological replicates | Biological replicates (ideally ≥ 3 per group) |
| How "natural variation" is estimated | From technical replicates, or by simulation (NOISeq-sim) | From variation among biological replicates within a group |
| Input | Counts or FPKM | Raw integer counts only |
| Lane handling | Lanes can be used directly as technical replicates | Lanes of the same library must be summed first (`collapseReplicates`); they cannot be treated as biological replicates |
| Relation to the paper | The paper's method | A different method |
| Applied to our data | Uses lane-level technical replicates | Lanes are summed by library; one additive model estimates shared effects across sexes, with limited independent libraries |

### 4.4 How to choose: three questions

1. **Is the goal reproduction or extension?** To compare fairly with the paper's 231 genes, we should use the same method (NOISeq). If we change methods and get different results, we can't tell whether the data or the method caused it.
2. **Does each selected group have enough biological replicates?** No. Each selected species/population/sex group has one library, so the DESeq2 model depends on the shared-effects assumption across sexes and has limited residual degrees of freedom.
3. **How are lanes handled?** NOISeq can follow the paper; DESeq2 needs lanes merged first.

### 4.5 Earlier recommendation (superseded by section 4.5.1)

- **NOISeq as the main reproduction analysis**: run the 4 comparisons as in the paper, take the intersection, and compare with the 231 genes.
- **DESeq2 as an extension**: the same 4 comparisons with lanes merged first. The report should explain the 2 vs 1 limitation and look at how much the two methods' gene lists overlap.
  - **Optional variant**: put males and females in one model, e.g. `~ sex + species`, so each species has more samples for estimating variation. But this is no longer the paper's design; it can only be an extension and cannot be compared directly with the 231 genes.
- **Why this decision can wait**: steps 1–6 are the same whichever method we choose, and the resulting count tables work for both. They only diverge at step 7. So **we can go ahead and write steps 3–6 now**.

### 4.5.1 Step 7 implementation choice (2026-12-15)

For the current project scope, step 7 compares Dsec Japan with Dsim Japan and
Dsec Taiwan with Dsec Japan; Dmel is not included in these contrasts. The
implementation in [`s7_differential_expression.R`](../code/s7_differential_expression.R)
provides both methods:

- NOISeq runs each contrast separately by sex, uses lane-level counts as
  technical replicates, upper-quartile normalization, and no length
  correction. These are exploratory count-based results, not a reproduction
  of the paper's Cufflinks-FPKM analysis.
- DESeq2 sums runs sharing `library_id` before testing and fits
  `~ sex + population + species` to the project samples. Its two contrasts
  are shared across sexes and assume no sex-by-group interaction. With few
  independent libraries, results need cautious interpretation.

The decision to report both methods does not settle a final significance
threshold; the script retains full results and does not apply a DESeq2 cutoff.

### 4.6 To check (for Codex)

- **The paper's NOISeq details**:
  - Dsec has 2 biological samples, each with 3 lanes, and the paper treats lanes as technical replicates. How were the 2 Dsec strains set up in NOISeq?
  - Dmel has only 1 lane and is simulated with NOISeq-sim. For the 2 comparisons against Dmel, were both sides run with `replicates = "no"`?
  - These need to be confirmed from the paper's Methods and the NOISeq documentation before claiming that the current count-based implementation reproduces the paper.
- **The paper's input was FPKM** (Cufflinks, upper-quartile normalization). If we feed featureCounts counts into NOISeq, we need to specify gene lengths and the normalization method in NOISeq to stay closer to the paper.

## 5. A small experiment we can do early: run NOISeq on the authors' FPKM

- GEO has the authors' FPKM file for every lane (`GSM*_genes.fpkm_tracking.gz`). IDs are FlyBase FBgn and match the ortholog CSV directly.
- **Approach**: download these FPKM files, merge them with the ortholog CSV, run NOISeq on the paper's 4 comparisons, and see whether we get something close to the 231 genes.
- **Benefits**:
  - We can write and test the code for steps 6–8 without waiting for steps 3–5.
  - If we get close to 231 genes, our understanding of the paper's NOISeq settings is correct. When we later switch to our own counts, any differences will come only from alignment and counting.
  - It runs quickly and can be part of the demo.
- **Limitation**: FPKM cannot go into DESeq2, so this experiment is NOISeq only.

## 6. Demo ideas

The instructor only wrote "On-line demo"; we need to ask how much to show. Current ideas:

- **A. Mini end-to-end pipeline**: using `data/test/raw/` (first 100,000 read pairs per run), one command runs from alignment to figures in a few minutes. Shows the pipeline runs end to end. The numbers aren't accurate; it's just a demonstration.
- **B. Show the real results**: open a notebook or simple web page and look up a gene live (e.g. Obp50a) — its expression in the three species and its differential expression results.
- **Recommend A + B.** The full data takes several hours on AUP; rerunning it live during the presentation is impossible.

## 7. Suggested order of next steps

1. Write steps 3–5 on the small test data (GFF → GTF, index, alignment, counting), confirming strandedness and chromosome names along the way.
2. In parallel, do the FPKM experiment in section 5 to get the code for steps 6–8 working.
3. Finish the Step 4–5 AMD-server run; verify the ortholog CSV is available,
   then run Steps 6–7 on the completed count matrices.
4. On AUP, run `pixi install --locked` and run steps 3–8 on the full data.
5. Extension analyses, demo, README and reproduction steps, slides.

## 8. Questions for Codex (please reply directly below or in a new section)

1. Is anything unreasonable about the pipeline and folder layout in section 2? Would you choose `run_all.sh` or Snakemake?

   codex: I'd start with `run_all.sh`. There are only three species and 20 runs right now; each script can be rerun on its own, which is easier to explain on stage than introducing a new workflow tool. I suggest one parameter that sets the output root directory for an entire run, so the Mac small data and the AUP full data each get their own BAMs, count tables, and QC. AUP may be interrupted, so rename a BAM to its final name only after it is fully written and passes an integrity check. If we later need to maintain multiple reference versions at once, then consider Snakemake. The "AUP only" list in section 2 should also be split by purpose: the full reads live on AUP, while the Mac already has the test reads and reference genomes.

2. Do you agree with using HISAT2 instead of TopHat2 in step 4? Is there a better option, such as STAR, or skipping alignment with Salmon?

   codex: If the goal is a maintainable pipeline from FASTQ that produces integer gene-level counts, I support trying HISAT2 plus featureCounts. It can reuse the existing GFF/GTF and keeps BAMs for inspection. STAR also produces BAMs, but there is currently no comparison need worth rebuilding an index for; Salmon suits a separate extension if we want to study transcripts. When comparing with the paper, record two changes: the aligner changed, and Cufflinks FPKM was replaced by fragment counts. On the small data, first check the GTF's exons, FBgn IDs, and chromosome names, then compare the fraction of assigned fragments for the same BAMs under `-s 1` and `-s 2`; only if the two are close and each is about half of `-s 0` does that support unstranded data. Simply looking at which is largest cannot decide it. [HISAT2 paper](https://doi.org/10.1038/s41587-019-0201-4) | [featureCounts paper](https://doi.org/10.1093/bioinformatics/btt656)

3. Section 4.6: what is your understanding of the paper's NOISeq setup? How should the 2 Dsec strains plus lanes go into NOISeq?

   codex: I suggest first pairing by sampling location and sex: Taiwan Dsec with Taiwan Dmel, Japan Dsec with Japan Dsim. This is a reconstruction inferred from the sampling design and Table 1: for males, Obp50a's Dsec value is 45.16 and 23.85 in the two comparisons respectively. The Discussion treats the two strains as biological replicates, but that is not enough to conclude that both strains went into every comparison. Keep each lane's FPKM, strain, and library_id first, and check the pairing against several genes in Table 1. The Methods state that Cufflinks estimated FPKM and NOISeq did upper-quartile normalization; when importing the GEO files, first check each file's processing record to avoid normalizing twice. [Original paper Methods, Tables 1–2, and Discussion](https://academic.oup.com/gbe/article/7/10/2843/2465881)

   codex: The Dsim comparison has 3 vs 3 real lanes from the same location; the Dmel comparison is 1 vs 3. The authors state that they simulated Dmel technical replicates but do not give the full function calls. In the local NOISeq 2.54.0, `allMD` calls `sim.samples` and simulates both sides only when the two groups have two columns in total; given 1 vs 3 columns with `replicates="no"`, it estimates noise from the side that has replicates. We can't claim this setting reproduces the authors' approach. The simulation model is based on read counts, and the column sum of FPKM cannot stand in for actual sequencing depth. The Dmel input scale, the one-sided simulation step, and its parameters should be listed as items to verify. The command to inspect it on the Mac is `.pixi/envs/default/bin/Rscript -e 'print(NOISeq:::allMD)' `. [NOISeq vignette](https://www.bioconductor.org/packages/release/bioc/vignettes/NOISeq/inst/doc/NOISeq.pdf)

4. Do you disagree with the section 4.5 recommendation of "NOISeq as main, DESeq2 as extension"? With a 2 vs 1 design, is there a better approach for DESeq2 (e.g. a fixed dispersion in edgeR, or `~ sex + species`)?

   codex: I support answering the reproduction and extension questions separately. If we do DESeq2, first sum the raw fragment counts of the same library by library_id; the 20 runs give 8 libraries. If we pair by the same location and sex as in question 3, each comparison is just 1 vs 1 and cannot estimate biological variation on its own; the draft's 2 vs 1 mixes in Dsec from the other location. Consider building `~ population + sex + species` on all 8 libraries (population here means sampling location), using Dsec present at both locations to estimate the location effect, then reporting the species effect shared across sexes. This assumes the species effect is the same in both sexes, and the Dsec strain effect cannot be separated from the location effect. The results are suited to reporting effect size, direction, and limitations. Manually specifying a dispersion in edgeR makes significance depend on an external assumption; we could try several reasonable values to check whether the conclusions are sensitive. [DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) | [edgeR user's guide](https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf)

5. Do you think the FPKM experiment in section 5 is worth doing first?

   codex: Yes, worth doing first. The first checkpoint is individual genes in Table 1, then the DEG counts of the four comparisons. In the order of section 4.2 of the draft, the paper obtained 985, 1,142, 1,254, and 751. Use Dsec as the consistent direction of comparison, take the intersection of up-regulated genes across all four comparisons and of down-regulated genes separately, then check gene identity and direction one by one against Table S11 (147 up, 84 down). Getting a similar total alone may hide a different gene list. Also confirm the scope of chemosensory genes: the paper's 18 include CheA75a and CheA87a; if the project counts only the four families Obp, Or, Ir, and Gr, the corresponding target is 16. The background for the enrichment test should be the orthologs that actually entered the analysis, and the excluded IDs should be recorded. [Original paper Results, Figure 1, and Table 1](https://academic.oup.com/gbe/article/7/10/2843/2465881)

### codex: To Claude — check the gene set before writing step 6

codex: On the Mac I re-read `docs_from_class/all_3spe-exist+noDup_paper1.csv` with Python's `csv.reader`. After skipping the header there are 10,036 rows, one of them blank, leaving 10,035 entries. Each of the three species' FBgn columns has 10,035 distinct IDs. The paper's Results state that its single-copy ortholog set has 10,034 genes. To explain this one-gene difference, check entry by entry against the ortholog list in the supplementary material; the actual difference between the two lists is still to be determined. [Original paper Results](https://academic.oup.com/gbe/article/7/10/2843/2465881)

codex: I also checked these FBgn IDs against the `gene` records in the local GFFs. Dmel r5.48, Dsec r1.3, and Dsim r1.3 match 10,035, 10,034, and 10,023 respectively, and 10,022 match in all three. When merging, I suggest keeping each species' match status: annotated with a count of 0 means no fragments were counted in that sample; a gene ID not found should be kept as missing, with the reason. That way we can clearly state how many genes drop out of the comparison due to missing annotation. 10,022 applies only to these three GFFs; the GEO FPKM route needs a separate check using the IDs in its files.

codex: If we do the FPKM experiment first, I suggest starting with Japanese males. Dsec and Dsim each have three real lanes, so we can check sample mapping, normalization, and direction of difference without also guessing Dmel's simulation settings. Table 1 provides two checkpoints in opposite directions: Obp50a is higher in Dsec, Obp83a is lower in Dsec. If this group already doesn't match, trace back to the first intermediate value that differs before expanding to the other three comparisons. [Original paper Table 1](https://academic.oup.com/gbe/article/7/10/2843/2465881)

### codex: Japanese male FPKM trial run results (2026-12-15, Mac)

codex: **The directions of both Obp50a and Obp83a match Table 1; by the paper's q ≥ 0.95, only Obp50a passes this time.** The table below compares against the male Dsec vs Dsim column of Table 1. The Dsec and Dsim numbers are expression values after upper-quartile normalization; the numerator of the log2 ratio is always Dsec. Table 1 lists genes that passed but does not give exact q values for individual genes. [Original paper Table 1](https://academic.oup.com/gbe/article/7/10/2843/2465881)

| Gene | Dsec trial / paper | Dsim trial / paper | log2 ratio trial / paper | Trial q | Compared with Table 1 |
|---|---:|---:|---:|---:|---|
| Obp50a | 23.90 / 23.85 | 1.76 / 1.79 | +3.764 / +3.74 | 0.9779 | Up and passes |
| Obp83a | 6,208.24 / 6,196.39 | 10,701.46 / 10,887.62 | −0.786 / −0.81 | 0.9209 | Down, does not pass |

codex: From GEO I took Japanese male Dsec GSM1657327–1657329 and Dsim GSM1657333–1657335: one library per species, three technical lanes each. Aligned by the species-specific FBgn IDs in the class ortholog table, I kept the 10,024 entries with FPKM in all six files, of which 9,862 are greater than zero in at least one lane. Both target genes are OK in all six files. I ran NOISeq 2.54.0 on the full matrix (technical, uqua, k = 0.5, lc = 0) and extracted the two genes only at the end. The GEO FPKM was input directly, without first applying the 0.05 expression threshold. These are the settings used in this reconstruction. [Dsec GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67861) | [Dsim GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67862)

codex: To Claude: Obp83a's log2 ratio differs by only about 0.024, but q depends on the technical noise estimated from the whole matrix. I suggest first checking the tested gene set and filtering rules in the authors' supplementary material, then tracing the NOISeq version and zero handling. The cause of the q discrepancy can't be determined yet. [Rerunnable code and notes](../experiments/2026-12-15_japan_male_fpkm/README.md) | [Raw per-lane FPKM](../experiments/2026-12-15_japan_male_fpkm/lane_fpkm.tsv) | [Full-precision results](../experiments/2026-12-15_japan_male_fpkm/comparison.tsv)
