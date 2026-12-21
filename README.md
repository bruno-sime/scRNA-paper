# Target-cell refinement for focused scRNA-seq reanalysis without prior isolation

This repository accompanies the study of marker-guided cell selection in zebrafish ventricular tissue and simulated single-cell data. Each selected population is reanalysed from its raw counts. The whole-tissue analysis provides a reference for interpreting the selected populations.

## Run the main workflow

Use a fresh working copy because runs replace tracked results. The original environment used R 4.5.2. See [session information](outputs/sessionInfo.txt) for package versions. Install Seurat, SeuratWrappers, Matrix, aricode, cowplot, ggplot2, mclust and splatter. Check that ReadAlevin is available in your environment. The repository does not include a locked environment.

1. Prepare the [Alevin inputs](data/README.md).
2. From the repository root, run the following command.

~~~sh
Rscript run.R
~~~

RUN_ALL.R runs scripts 01, 02, 03, 04, 06, 08, 09, 10 and 11 in order. Logs go to ../logs. Tables, figures and intermediate objects go to outputs/. The final export writes generated_results.tex and five PDFs under outputs/manuscript/. To export directly into an existing LaTeX project, set SCRNA_PAPER_DIR to its absolute path. Files with matching names will be overwritten.

To regenerate only the manuscript files from the checked-in results, run the following command from the repository root.

~~~sh
Rscript 11_export_manuscript_values.R
~~~

## Main results

[Primary analysis](outputs/tables/summary_metrics.csv)

| Branch | Cells | Clusters | Unique markers |
|---|---:|---:|---:|
| Baseline | 9,710 | 28 | 2,736 |
| Loose | 411 | 4 | 4,742 |
| Strict | 229 | 2 | 2,699 |

The strict score threshold was zero. Ties were excluded, leaving 2.36% of cells. Marker counts describe within-branch contrasts and do not establish cell identity.

[Held-out benchmark](outputs/tables/robust_benchmark_per_run.csv) across 27 datasets with nine parameter combinations and three replicates each. Values are unweighted means of per-dataset metrics.

| Method | Precision | Recall | F1 |
|---|---:|---:|---:|
| Seurat cluster annotation | 0.856 | 0.831 | 0.825 |
| Loose | 0.058 | 1.000 | 0.108 |
| Strict | 0.551 | 0.953 | 0.645 |
| Discovery and refinement | 0.130 | 0.312 | 0.172 |

## Supplementary analyses and limits

- [Diagnostics](diagnostics/) contains barcode correspondence and marker detection results.
- [QC and reclustering](qc_sensitivity/) contains two separate analyses. Files beginning with qc_v2_ describe conservative filtering. The compressed classification table includes all candidate and rejected barcodes. The remaining files describe matched reclustering, including session_info.txt.
- The supplementary baseline has 27 clusters for 9,710 cells. The primary baseline has 28. The reason for this difference is unresolved. Interpret cluster identifiers 15 and 23 only within the supplementary analysis. Use cell barcodes for comparisons across runs.
- Conservative QC retained 3,387 cells, including 300 of 411 loose-selected cells. RUN_ALL.R does not regenerate the supplementary analyses. The [original scripts and input requirements](supplementary/README.md) are provided separately.

## Citation

Use [CITATION.cff](CITATION.cff) for software attribution and record the exact commit used. The manuscript and software may have different author lists.
