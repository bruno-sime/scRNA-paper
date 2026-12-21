library(Seurat)

baseline <- readRDS("outputs/rds/baseline.rds")
loose <- readRDS("outputs/rds/loose.rds")
strict <- readRDS("outputs/rds/strict.rds")

summary <- data.frame(
  method=c("baseline","loose","strict"),
  cells=c(ncol(baseline), ncol(loose), ncol(strict)),
  clusters=c(length(unique(Idents(baseline))),
             length(unique(Idents(loose))),
             length(unique(Idents(strict))))
)

write.csv(summary, "outputs/tables/final_summary.csv", row.names=FALSE)

# Consolidated metrics file for downstream analysis
summary_metrics <- read.csv("outputs/tables/summary_metrics.csv")
sensitivity <- read.csv("outputs/tables/sensitivity.csv")

contextual_detection <- data.frame()
if (file.exists("outputs/tables/contextual_detection_frequency.csv")) {
  contextual_detection <- read.csv("outputs/tables/contextual_detection_frequency.csv")
}

robust_summary <- data.frame()
if (file.exists("outputs/tables/robust_benchmark_summary.csv")) {
  robust_summary <- read.csv("outputs/tables/robust_benchmark_summary.csv")
}

analysis_metrics <- data.frame(
  source = character(),
  method = character(),
  metric = character(),
  value = numeric(),
  stringsAsFactors = FALSE
)

for (i in seq_len(nrow(summary_metrics))) {
  analysis_metrics <- rbind(
    analysis_metrics,
    data.frame(source = "summary_metrics", method = summary_metrics$method[i], metric = "cells", value = summary_metrics$cells[i]),
    data.frame(source = "summary_metrics", method = summary_metrics$method[i], metric = "clusters", value = summary_metrics$clusters[i]),
    data.frame(source = "summary_metrics", method = summary_metrics$method[i], metric = "unique_detected_markers", value = summary_metrics$unique_detected_markers[i]),
    data.frame(source = "summary_metrics", method = summary_metrics$method[i], metric = "cluster_size_entropy", value = summary_metrics$cluster_size_entropy[i])
  )
}

for (i in seq_len(nrow(sensitivity))) {
  analysis_metrics <- rbind(
    analysis_metrics,
    data.frame(source = "sensitivity", method = "strict_threshold_scan", metric = paste0("quantile_", sensitivity$quantile[i]), value = sensitivity$n_cells_strictly_above[i])
  )
}

if (nrow(contextual_detection) > 0) {
  analysis_metrics <- rbind(
    analysis_metrics,
    data.frame(
      source = "contextual_detection_frequency",
      method = "all_vs_target",
      metric = "mean_contextual_frequency_difference",
      value = mean(contextual_detection$contextual_frequency_difference, na.rm = TRUE)
    )
  )
}

if (nrow(robust_summary) > 0) {
  for (i in seq_len(nrow(robust_summary))) {
    analysis_metrics <- rbind(
      analysis_metrics,
      data.frame(
        source = "robust_benchmark",
        method = robust_summary$method[i],
        metric = paste0("mean_", robust_summary$metric[i]),
        value = robust_summary$mean[i]
      )
    )
  }
}

write.csv(analysis_metrics, "outputs/tables/metrics_for_analysis.csv", row.names = FALSE)

# Machine-readable definition of the method. Benchmarking is explicitly marked
# as an evaluation component and is not represented as a method stage.
pipeline_steps <- data.frame(
  component = c(rep("method", 7), "evaluation"),
  step_id = 1:8,
  step_name = c(
    "Input raw count matrix and cell metadata",
    "Quality control",
    "Obtain prior markers or discover candidate markers",
    "Compute cell-level marker rule or module score",
    "Retain target-selected cell barcodes; preserve master object",
    "Recompute CLR normalization and variable features in retained cells",
    "PCA, neighbor graph, clustering, UMAP, and marker testing",
    "Independent synthetic benchmark on a common held-out cell universe"
  ),
  script = c(
    "01_preprocessing.R",
    "01_preprocessing.R",
    "02_pipelines.R or 10_robust_benchmark.R",
    "02_pipelines.R",
    "02_pipelines.R",
    "02_pipelines.R",
    "02_pipelines.R + 03_metrics.R",
    "10_robust_benchmark.R"
  ),
  main_output = c(
    "Seurat count object",
    "QC-passing cells",
    "marker panel",
    "cell-level selection variable",
    "retained barcode set and unchanged full-data branch",
    "branch-specific normalized object",
    "target-focused clusters and marker tables",
    "selection ARI/NMI, precision, recall, and F1"
  ),
  stringsAsFactors = FALSE
)

write.csv(pipeline_steps, "outputs/tables/pipeline_flowchart_steps.csv", row.names = FALSE)
