# Expression Divergence of Chemosensory Genes between *Drosophila sechellia* and Its Sibling Species and Its Implications for Host Shift

### Members

* Maurice Richter, StudentID: 115509807
* 顧韻宜, StudentID: 115753133
* 葛洪亮, StudentID: 114753136

### Demo

Recreate the four-way overlap figure from the differential-expression tables included in this repository. From the repository root, run the following commands.

```sh
# Install the locked Pixi environment for Linux x86-64 or Apple Silicon macOS.
pixi install --locked
demo_dir=$(mktemp -d)
pixi run Rscript code/s8_interpret_results.R --out-dir "$demo_dir/tables" --figures-dir "$demo_dir/figures"
echo "$demo_dir/figures/step8_four_way_venn.png"
```

Open the printed PNG path. The central overlap contains 70 genes with higher expression and 71 with lower expression in *D. sechellia*. [Reference figure](results/figures/step8_four_way_venn.png)

## Folder organization and project information

### docs

The [detailed analysis report](docs/analysis-report.md) describes the comparisons, limitations and reproducibility commands. The group presentation is pending.

### data

The 20 paired-end runs comprise eight antennal libraries. Each *D. sechellia* and *D. simulans* library was sequenced on three lanes (technical replicates). Each *D. melanogaster* library has one lane. FastQC recorded 101 bases per read in all 40 FASTQ files. The table counts each read pair once. [Sample sheet](data/metadata/sample_sheet_template.csv) · [FastQC measurements](results/qc/multiqc/multiqc_data/multiqc_fastqc.txt)

| GEO source | Species and population | Runs | Read pairs | Compressed FASTQ size (AUP) |
| --- | --- | ---: | ---: | ---: |
| [GSE67587](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67587) | *D. sechellia*, Taiwan | 6 | 195,747,265 | 35.99 GB |
| [GSE67861](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67861) | *D. sechellia*, Japan | 6 | 204,444,624 | 38.59 GB |
| [GSE67862](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67862) | *D. simulans*, Japan | 6 | 191,789,077 | 36.03 GB |
| [GSE99545](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE99545) | *D. melanogaster*, Taiwan | 2 | 218,451,979 | 43.28 GB |
| **Total** | | **20** | **810,432,945** | **153.89 GB** |

Compressed sizes were measured on the AUP server by summing the file sizes of the 40 FASTQ files listed in the sample sheet (153,893,805,960 bytes total, using decimal GB). Raw FASTQ files are downloaded separately. Reference genome FASTA and annotation GFF files came from FlyBase releases dmel r5.48, dsec r1.3 and dsim r1.3. The six compressed reference files total 334,669,839 bytes. [Reference sources and checksums](data/reference/SOURCES.tsv)

### code

| Steps | Analysis | Tools used |
| --- | --- | --- |
| 1–2 | Download paired reads and check read quality | SRA Toolkit 3.4.1, FastQC 0.13.0, MultiQC 1.35 |
| 3 | Download FlyBase references, convert GFF to GTF and build genome indexes | [s3_download_reference.py](code/s3_download_reference.py), [s3_prepare_reference.py](code/s3_prepare_reference.py), HISAT2 2.2.3 |
| 4 | Align reads and sort alignments | [s4_align.py](code/s4_align.py), HISAT2 2.2.3, SAMtools 1.25 |
| 5 | Count fragments per gene | [s5_count.py](code/s5_count.py), featureCounts 2.1.1 |
| 6 | Match genes across the three species | Project Python script and instructor-provided ortholog table |
| 7–8 | Test differential expression, compare gene lists and plot results | R 4.5.3, NOISeq 2.54.0, DESeq2 1.50.2 |

Shiao et al. used TopHat 2.0.6, Cufflinks 2.0.0 and NOISeq. We used HISAT2 and featureCounts for alignment and quantification, adjusted for species-specific gene lengths, and added a DESeq2 analysis for selected comparisons. [Commands and inputs](code/README.md) · [Locked software versions](pixi.lock)

### results

We reproduced the paper’s four species-by-sex comparisons by comparing Taiwan *D. sechellia* with *D. melanogaster* and Japan *D. sechellia* with *D. simulans*, separately for females and males. Of 10,022 matched orthologs, **141 genes** showed significant differences in the same direction across all four comparisons. **91** also appeared among the paper’s 231 genes, all with matching direction. Eight of our 141 genes were chemosensory, **2.91 times** the expected number (BH-adjusted Fisher p = 0.022).

- [Four-way overlap figure](results/figures/step8_four_way_venn.png)
- [141 genes and their expression directions](results/step8/step8_four_way_genes.tsv)
- [Chemosensory enrichment table](results/step8/step8_four_way_enrichment.tsv)
- [All results](results/)

## References

- Shiao et al. (2015). Expression divergence of chemosensory genes between *D. sechellia* and its sibling species. [Original study](https://doi.org/10.1093/gbe/evv183)
- Noble (2009). A quick guide to organizing computational biology projects. [Project organization](https://doi.org/10.1371/journal.pcbi.1000424)
- Read preparation and quality control. [SRA Toolkit](https://github.com/ncbi/sra-tools) · [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) · [Ewels et al., MultiQC](https://doi.org/10.1093/bioinformatics/btw354)
- Alignment and counting. [Kim et al., HISAT2](https://doi.org/10.1038/s41587-019-0201-4) · [Danecek et al., SAMtools](https://doi.org/10.1093/gigascience/giab008) · [Liao et al., featureCounts](https://doi.org/10.1093/bioinformatics/btt656)
- Differential expression. [Tarazona et al., NOISeq](https://doi.org/10.1093/nar/gkv711) · [Love et al., DESeq2](https://doi.org/10.1186/s13059-014-0550-8)
