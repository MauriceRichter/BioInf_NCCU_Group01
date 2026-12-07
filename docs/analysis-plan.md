# Analysis plan

The course presentation (PPTX/PDF) and supporting project documents belong in
this folder.

## Objective

Reproduce the paper's antennal chemosensory-gene expression analysis as far as
the assignment data allow, then compare the results with an updated workflow.
Use DESeq2 for differential-expression testing instead of NOISeq.

## Scope and comparisons

The current data cover *D. sechellia* from Taiwan and Japan, and *D. simulans*
from Japan. The presentation's proposed additional *D. melanogaster* data
(GSE99545) are outside the assignment unless the group confirms otherwise.

Keep the biological questions distinct:

1. *D. sechellia* (Japan) versus *D. simulans* (Japan): species comparison
   within the Japanese samples.
2. *D. sechellia* (Taiwan) versus *D. sechellia* (Japan): population/location
   comparison within one species.

The second comparison is not a species comparison. Do not combine these
contrasts into one interpretation without checking the design and metadata.
The presentation describes six runs per series and says one run represents one
sample; verify the biological replicate and sex assignments against GEO/SRA
before setting the DESeq2 design.

## Proposed workflow

1. **Acquire and document data** — retrieve SRA run accessions and sample
   metadata for GSE67587, GSE67861, and GSE67862. Record source URLs, accession
   IDs, species, population, sex, replicate, and file names in the sample
   sheet.
2. **Read QC** — run FastQC and summarize with MultiQC; document any trimming
   decision and its reason.
3. **Reference-based quantification** — use the appropriate reference genome
   and annotation for each species. The presentation lists the paper's older
   FlyBase versions (Dmel r5.48, Dsim r1.3, Dsec r1.3); verify availability
   and decide whether to use these for reproduction, newer releases for the
   updated analysis, or both. Record the exact versions and quantification
   method.
4. **Build gene-level count tables** — retain raw integer counts suitable for
   DESeq2. Keep species-specific quantification distinct, then use the
   instructor-provided ortholog table
   (`all_3spe-exist+noDup_paper1.csv`) to match orthologs for cross-species
   comparisons. Confirm how the table is obtained and versioned.
5. **Differential expression with DESeq2** — validate the sample sheet and
   replicate structure first, then define and document a design appropriate
   for each contrast. Use DESeq2's size-factor normalization and model-based
   testing; do not input TPM/FPKM or values from a normalized expression
   matrix as counts.
6. **Compare and report** — compare the updated results with the paper's
   reported findings (including the reported 231 differing genes and
   chemosensory-gene enrichment) and explain differences in data, references,
   methods, and thresholds. Treat the paper's values as benchmarks, not as
   guaranteed outcomes. Recreate expression-pattern clustering only if it is
   needed for the project and document the method.

## Decisions to confirm before analysis

- Exact run accessions, sample-to-run mapping, sex, and biological replicates.
- Whether the primary goal is a like-for-like reproduction using the paper's
  reference releases, an updated-reference reanalysis, or both.
- The read quantification tool and version. Choose a method that produces
  gene-level counts appropriate for DESeq2, and use it consistently within
  each comparison.
- DESeq2 design terms and contrasts after inspecting the sample metadata.
- Which multiple-testing criterion and effect-size thresholds to use. Report
  them explicitly rather than assuming NOISeq's `q >= 0.95` has a direct
  equivalent.
- Whether to include GSE99545 and expand to the full three-species comparison.

## Working conventions

- Store sample metadata and provenance under `data/metadata/`.
- Store scripts under `analysis/`; keep generated files under `data/processed/`
  and `results/`.
- Do not commit FASTQ files or generated large intermediate files.
- Record software versions, commands, reference/annotation versions, and
  analysis parameters alongside results.
