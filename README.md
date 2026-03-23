# Marker Gene-Guided Subsetting Pipeline for scRNA-seq

This repository contains an R-based single-cell RNA-seq (scRNA-seq) workflow designed to:
- mitigate signal shadowing in heterogeneous datasets
- isolate target cell populations using marker genes
- compare baseline analysis against marker-guided subsetting (loose and strict modes)
- produce publication-ready tables and figures

## 1) Overview

The core strategy evaluates three analytical configurations:

1. Baseline: global analysis using all cells
2. Loose subsetting: permissive marker-expression filter
3. Strict subsetting: module score-based filtering with thresholding

Primary objectives:
- improve recovery of biologically relevant markers
- enhance interpretability of target cell populations
- reduce background-driven masking effects during downstream analysis

## 2) Results Included in This Repository

### 2.1 Final Summary (tables/final_summary.csv)

| method   | cells | clusters |
|----------|-------|----------|
| baseline | 9710  | 27       |
| loose    | 411   | 6        |
| strict   | 227   | 4        |

### 2.2 Comparative Metrics (tables/summary_metrics.csv)

| method   | cells | clusters | markers | entropy |
|----------|-------|----------|---------|---------|
| baseline | 9710  | 27       | 13467   | 3.0762  |
| loose    | 411   | 6        | 5680    | 1.7269  |
| strict   | 227   | 4        | 3676    | 1.3802  |

### 2.3 Simulation-Based Validation (tables/simulation_validation.csv)

| metric              | value   | n_cells | n_clusters |
|---------------------|---------|---------|------------|
| adjusted_rand_index | 0.07824 | 4000    | 7          |

### 2.4 Additional Analyses

- Threshold sensitivity: tables/sensitivity.csv
- Clustering stability: tables/stability.csv
- Signal shadowing figure: figures/signal_shadowing.png

## 3) Repository Structure

```text
.
├── README.md
├── figures/
│   ├── fig1_umap_comparison.(png|pdf)
│   ├── fig2_quality_metrics.(png|pdf)
│   ├── fig3_sensitivity_analysis.(png|pdf)
│   ├── fig4_cluster_distribution.(png|pdf)
│   ├── fig5_feature_expression.(png|pdf)
│   ├── fig6_method_comparison.(png|pdf)
│   ├── fig7_marker_venn.(png|pdf)
│   ├── fig8_clockface_profile.(png|pdf)
│   └── signal_shadowing.png
├── rds/
│   ├── all_cells.rds
│   ├── baseline.rds
│   ├── loose.rds
│   └── strict.rds
└── tables/
    ├── final_summary.csv
    ├── sensitivity.csv
    ├── simulation_validation.csv
    ├── stability.csv
    └── summary_metrics.csv
```

## 4) Pipeline Scripts (Recommended for Versioning)

For full reproducibility on GitHub, include the script directory containing:

- 00_validate_pipeline.R
- 01_preprocessing.R
- 02_pipelines.R
- 03_metrics.R
- 04_signal_shadowing.R
- 05_simulation.R
- 06_sinsitivity_analysis.R
- 07_stability.R
- 08_tables_and_exports.R
- 09_publication_figures.R
- helpers.R
- run.R or RUN_ALL.R (if available)

## 5) Requirements

### 5.1 Software
- R >= 4.2
- Recommended: RStudio

### 5.2 R Packages
Core packages used across the pipeline:

- Seurat
- ggplot2
- dplyr
- tidyr
- scales
- cowplot
- mclust
- splatter
- aricode

Optional packages (used in specific figure modules):
- VennDiagram
- ggalluvial

### 5.3 Dependency Installation

```r
install.packages(c(
  "Seurat", "ggplot2", "dplyr", "tidyr", "scales", "cowplot",
  "mclust", "splatter", "aricode", "VennDiagram", "ggalluvial"
))
```

## 6) Running the Full Pipeline

### 6.1 Sequential Execution

```r
source("script/00_validate_pipeline.R")
source("script/01_preprocessing.R")
source("script/02_pipelines.R")
source("script/03_metrics.R")
source("script/04_signal_shadowing.R")
source("script/05_simulation.R")
source("script/06_sinsitivity_analysis.R")
source("script/07_stability.R")
source("script/08_tables_and_exports.R")
source("script/09_publication_figures.R")
```

### 6.2 Expected Output Order

1. rds/all_cells.rds
2. rds/baseline.rds, rds/loose.rds, rds/strict.rds
3. tables/summary_metrics.csv
4. figures/signal_shadowing.png
5. tables/simulation_validation.csv
6. tables/sensitivity.csv
7. tables/stability.csv
8. tables/final_summary.csv
9. figures/*.png and figures/*.pdf

## 7) Quick Interpretation Notes

- Baseline preserves global structure but retains higher heterogeneity
- Loose subsetting substantially reduces cell count and cluster complexity
- Strict subsetting provides higher selectivity for the target population
- Lower entropy in loose/strict outputs indicates more concentrated profiles
- Simulation ARI should be interpreted alongside scenario design and benchmark comparisons

## 8) Reproducibility Best Practices

For peer review and publication readiness, we recommend:

- setting deterministic seeds across all scripts (set.seed)
- versioning the complete script directory used for final outputs
- exporting sessionInfo() for environment tracking
- documenting dataset accessions (GEO/SRA/DOI)
- versioning generated figures and summary tables
- reporting clustering and threshold parameters in the manuscript

## 9) Suggested Manuscript Statements

```text
Code Availability:
The full pipeline source code, generated tables, and publication-ready figures
are available in this GitHub repository.

Data Availability:
Processed objects are provided under the rds/ directory.
Raw and processed accession numbers (GEO/SRA) should be listed here.
```

## 10) Troubleshooting

### Package not found
- Install the missing package with install.packages()
- Restart the R session after installation

### Missing .rds file
- Confirm that the upstream script stage has completed successfully
- Verify relative paths (script/, rds/, tables/, figures/)

### Cross-machine result differences
- Check R version and package versions
- Compare environment metadata via sessionInfo()

## 11) License

Define the project license (recommended: MIT).

Example:
- MIT License
- Copyright (c) 2026 Author Name

## 12) Contact

Author: Bruno Sime (update with full preferred authorship format)

If this repository supports a manuscript, include:
- manuscript title
- journal name (when available)
- DOI (when available)
