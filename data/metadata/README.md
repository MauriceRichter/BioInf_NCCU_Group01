# Sample metadata

Use `sample_sheet_template.csv` as the input for the download scripts
(`code/s1_s2_prepare_data.py`). It lists 20 paired-end
SRA runs: the 18 runs of the three assignment GEO series plus the two
*D. melanogaster* runs of GSE99545, which the paper uses as the outgroup.

Each row represents one SRA **run**. The `fastq_1` and `fastq_2` fields are
the expected output filenames.

## Replicate structure: runs are sequencing lanes

The paper's Methods state that the six barcoded libraries of each series were
pooled and sequenced on three lanes, and that the three lanes were used as
**technical replicates** for NOISeq. GEO labels these runs `rep1`–`rep3`, so:

- `library_id` names one library (species, population, sex), e.g. `Dsec_TW_M`.
- `lane` is the lane number (GEO's `rep1`–`rep3`). Runs that share a
  `library_id` are technical replicates of the same library, **not**
  biological replicates.
- *D. melanogaster* (GSE99545) has one lane per sex; the paper simulated its
  technical replicates with NOISeq-sim.
- The paper treats the two *D. sechellia* strains (Taiwan `Tuson`, Japan
  `k-s10`) as two biological replicates of *D. sechellia*.

For a count-based model such as DESeq2, sum the lanes of each library first
(for example with DESeq2's `collapseReplicates` and `library_id`).

Sources:

- [GSE67587 (D. sechellia, Taiwan)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67587);
  SRA BioProject [PRJNA280377](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA280377).
- [GSE67861 (D. sechellia, Japan)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67861);
  SRA BioProject [PRJNA281082](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA281082).
- [GSE67862 (D. simulans, Japan)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67862);
  SRA BioProject [PRJNA281084](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA281084).
- [GSE99545 (D. melanogaster, Taiwan)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE99545);
  SRA BioProject [PRJNA388757](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA388757).
- Shiao et al. (2015), Methods: lanes used as technical replicates.

## Chemosensory gene list

`chemosensory_orthologs.tsv` lists the 202 chemosensory genes in the ortholog
table, made by `code/make_chemosensory_list.py`. Family sizes match Shiao et al.
2015 (Results): 51 Obp, 48 Or, 45 Gr, 34 Ir, 20 CheA/B, 4 Csp.
