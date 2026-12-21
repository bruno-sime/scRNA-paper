# Zebrafish ventricular scRNA-seq inputs

The study cites [BioProject PRJNA1445062](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1445062). This workflow begins with unfiltered gene counts from Salmon Alevin 1.10.2. FASTQ reads cannot be passed directly to the R scripts.

Obtain the processed matrices associated with PRJNA1445062 and place them in an isolated repository checkout. Each data/raw/zebrafish/{7DPI,13DPI,21DPI}/alevin/ directory must contain quants_mat.gz, quants_mat_rows.txt and quants_mat_cols.txt. Use the original Alevin binary counts and matching row and column labels. The checksums below refer to the exact files used in the study. Install Seurat, SeuratWrappers, tximport and fishpond. From the repository root run the following checks.

~~~sh
shasum -a 256 -c data/Alevin.sha256
Rscript data/verify_inputs.R
~~~

The script checks barcode identity, detected features, total counts and the original >50 feature criterion against the archived QC table. It does not perform clustering.

| Time after injury | Sample | Input barcodes | Retained |
|---|---|---:|---:|
| 7 days | S1 | 183398 | 2084 |
| 13 days | S3 | 192052 | 4389 |
| 21 days | S2 | 182897 | 3237 |

Each sample has 17474 features. Each cmd_info.json records two lanes, library type ISR, barcode geometry 1[1-9,22-30,44-52], UMI geometry 1[53-60] and read geometry 2[1-end]. The same index sequence hash appears in each aux_info/meta_info.json. The index build, transcript-to-gene map, barcode whitelist and mapping from local FASTQ names to public run accessions still require independent documentation for read-level reconstruction.

Use a separate working copy for historical supplementary objects. See [supplementary instructions](../supplementary/README.md).
