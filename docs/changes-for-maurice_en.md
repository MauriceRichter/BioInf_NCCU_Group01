# Changes to Steps 6–8 (draft, 2026-12-20)

> Draft. Not yet sent to Maurice.

## Message to send to Maurice

> Hi Maurice, I built on your Steps 6–8 in `yunyi_Dev` and added three things:
> 1. Gene length correction
> 2. A Dsec vs Dmel comparison, so we can compare with the paper's 231 genes
> 3. A chemosensory gene enrichment analysis, to see whether smell and taste genes are over-represented
>
> Your original results are kept in `results/archive/raw_counts/`; the new ones are now in the main `results/` folders. Everything is pushed to `yunyi_Dev`. Have you been changing Steps 6–8 recently? I don't want us to edit the same parts. There are also a few things I'd like us to decide together, listed at the end of the notes.

## 1. What changed

| Step | Original code | Paper | What I changed | Why |
|---|---|---|---|---|
| 6 Merge | Outputs read counts only | Uses FPKM, which already accounts for gene length | Also outputs a gene length table | Steps 7 and 8 need it for the correction |
| 7 NOISeq | Uses read counts directly | Uses FPKM | Divides counts by each species' own gene lengths first | About half of the genes differ in length between Dsec and Dsim, and longer genes collect more reads |
| 7 DESeq2 | No length correction | Does not use DESeq2 | Passes gene lengths to DESeq2 for correction | Same as above |
| 7 Comparisons | No Dmel comparison | Dsec vs Dmel, males and females separately | Added Taiwan Dsec vs Taiwan Dmel (NOISeq only) | The paper's 231 genes need these two comparisons |
| 8 Heatmaps | Uses CPM, not corrected for length | Ranks by FPKM | Uses TPM, which is corrected for length; fixed the title and color note | Longer genes have an advantage within the same plot |
| 8 Overlap plot | Male/female overlap only | Overlap of four comparisons | Added a four-way overlap plot and gene list | Matches Figure 1 in the paper |
| 8 Enrichment | Code was ready, but not run because there was no gene list | 18 of the 231 genes are chemosensory | Added a list of 202 genes, two more families (CheA/B and Csp), and enrichment for the four-way overlap | This is one of the paper's main results |

Dmel has only one lane per sex, so I simulated three lanes from it. The paper also used simulation (NOISeq-sim).

**To see the code:**

- Length correction: commits `962db40` (Step 6, NOISeq) and `ea7efeb` (DESeq2, Step 8)
- Dmel and enrichment: commits `2432e00` (Step 7) and `d1b5805` (Step 8)
- Gene list: `code/make_chemosensory_list.py` creates `data/metadata/chemosensory_orthologs.tsv`. The sizes of all six families match the paper.

## 2. How the results differ

Significant genes in NOISeq (prob ≥ 0.95):

| Comparison | Original | Length-corrected | Paper |
|---|---:|---:|---:|
| Japan Dsec vs Dsim, male | 1,560 | 1,189 | 1,254 |
| Japan Dsec vs Dsim, female | 812 | 415 | 751 |
| Taiwan Dsec vs Dmel, male | Not done | 903 | 985 |
| Taiwan Dsec vs Dmel, female | Not done | 921 | 1,142 |
| Significant in all four, same direction | Not done | 141 (70 up, 71 down) | 231 (147 up, 84 down) |

- **The two methods agree**: in Japan Dsec vs Dsim, 377 genes are significant in both sexes in the same direction. Of these, 376 are also significant in DESeq2, in the same direction.
- **We find fewer genes than the paper, and I could not find out why**: I also ran NOISeq on the authors' published FPKM values with 12 different settings, and every run gave fewer genes than the paper. The paper does not report the NOISeq version or some of the settings.
- **Our expression values are close to the authors'**: the correlations for the 8 sample groups are 0.980–0.986.

Chemosensory enrichment (genes significant in all four comparisons):

| | Ours | Paper |
|---|---:|---:|
| Chemosensory genes / all genes | 8 / 141 | 18 / 231 |
| Fold over chance | 2.9 (p = 0.006) | 4.3 |

- **Same direction as the paper**, but a smaller effect. We only have 8 genes, so treat the fold value as a rough guide.
- **Mostly from Obp**: 6 genes, 9.2 times the number expected. No other family is significant on its own.
- **The 8 genes**: `CheA87a`, `Obp19a`, `Obp50a`, `Obp56d` and `Or85c` are higher in Dsec; `Obp56e`, `Obp99c` and `Obp99d` are lower.
- **Each comparison separately (NOISeq)**: all four comparisons between Dsec and another species show enrichment. Taiwan Dsec vs Japan Dsec does not.
- **DESeq2 shows no significant overall enrichment** (Japan Dsec vs Dsim, p = 0.07). It calls 4,627 genes significant.

## 3. Where the files are

| Version | Location |
|---|---|
| **Final**: length correction, Dmel and enrichment | `results/differential/`, `results/step8/`, `results/figures/` |
| Your original results | `results/archive/raw_counts/` |
| With length correction only | `results/archive/length_corrected/` |

- The commands to rerun everything are in `code/README.md`, Steps 6–8.
- Steps 7 and 8 now use the final method by default. Use `--lengths none` for the original method.
- Only the final heatmaps have the fixed title and color note.

## 4. Known problems

- **Counts are too low for overlapping Dmel genes**: featureCounts discards reads that fall on two genes at once, so about 120 genes have almost no Dmel reads. Of these, 76 (male) and 79 (female) are expressed in the authors' data, so they wrongly look higher in Dsec. I have kept them for now and plan to explain this in the report.
- **5 of the 141 genes need caution** for the same reason: `CG30100`, `CG30343`, `Ctr1B`, `JhI-26`, `Pmi`.
- **Three genes differ a lot from the authors' values, and I don't know why**: in Japan male Dsim, our values are about 4–5 times higher for `Gr64f` and `Ir84a`, and about 2.6 times higher for `Or35a`.

## 5. Things to decide together

1. Are you OK with the version now in the main `results/` folders as our final results? I chose it because it has the length correction and can be compared with the paper's four comparisons.
2. Should we include Dmel in the report?
3. I have kept the overlapping genes and would only explain the problem in the report. Is that OK with you?
4. Should we also do a GO enrichment analysis (all functional categories)? If so, who does it?
5. Who makes the slides?
