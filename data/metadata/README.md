# Sample metadata

Use `sample_sheet_template.csv` as the input for the data-preparation script.
Add one row per SRA **run** and populate `run_accession`, `geo_series`, and
`library_layout` from GEO/SRA records. The preparation script currently
expects paired-end reads (`PAIRED` or `PAIRED-END`).

Also verify the run-to-biological-sample mapping, species, population, sex,
and replicate before downstream analysis. Do not infer replicate labels from
file names alone. The presentation lists 18 runs across GSE67587, GSE67861,
and GSE67862, but the run accessions must be obtained from GEO/SRA metadata.
