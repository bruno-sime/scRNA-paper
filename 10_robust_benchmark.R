library(splatter)
library(Seurat)
library(mclust)
library(aricode)
library(ggplot2)

set.seed(42)

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

scenarios <- expand.grid(
  rare_fraction = c(0.02, 0.05, 0.10),
  de_prob = c(0.05, 0.10, 0.20),
  replicate_id = 1:3,
  stringsAsFactors = FALSE
)

run_cluster <- function(obj, resolution = 0.8, dims = 1:15) {
  obj <- NormalizeData(
    obj,
    normalization.method = "CLR",
    margin = 1,
    verbose = FALSE
  )
  obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = max(dims), verbose = FALSE)
  obj <- FindNeighbors(obj, dims = dims, verbose = FALSE)
  obj <- FindClusters(obj, resolution = resolution, verbose = FALSE)
  obj
}

safe_nmi <- function(x, y) {
  if (length(x) < 2 || length(unique(x)) < 2 || length(unique(y)) < 2) {
    return(NA_real_)
  }
  NMI(as.character(x), as.character(y))
}

# Stratification keeps both ground-truth groups represented in the independent
# marker-discovery/training and evaluation partitions.
stratified_split <- function(labels, train_fraction = 0.5, seed = 42) {
  set.seed(seed)
  groups <- split(names(labels), labels)
  train <- unlist(lapply(groups, function(cells) {
    n_train <- max(1L, floor(length(cells) * train_fraction))
    sample(cells, n_train)
  }), use.names = FALSE)
  list(train = train, evaluation = setdiff(names(labels), train))
}

# The confirmatory marker panel is learned only in the training partition. This
# emulates markers obtained from an independent pilot/reference experiment and
# prevents the evaluation cells from contributing to marker selection.
derive_confirmatory_markers <- function(count_matrix, labels, train_cells,
                                        rare_group, n_markers = 20) {
  rare_train <- train_cells[labels[train_cells] == rare_group]
  background_train <- train_cells[labels[train_cells] != rare_group]
  avg_rare <- rowMeans(count_matrix[, rare_train, drop = FALSE] + 1)
  avg_background <- rowMeans(count_matrix[, background_train, drop = FALSE] + 1)
  lfc <- log2(avg_rare / avg_background)
  head(names(sort(lfc, decreasing = TRUE)), n_markers)
}

# Fit matched control features using training cells only, then freeze the
# marker/control sets before scoring evaluation cells.
fit_module_score <- function(normalized_matrix, markers, training_cells,
                             nbin = 10, control_per_marker = 100,
                             seed = 42) {
  markers <- intersect(markers, rownames(normalized_matrix))
  if (length(markers) == 0) stop("No marker available for module scoring.")

  training_average <- Matrix::rowMeans(
    normalized_matrix[, training_cells, drop = FALSE]
  )
  set.seed(seed)
  feature_rank <- rank(training_average, ties.method = "random")
  feature_bin <- pmin(
    nbin,
    ceiling(feature_rank / (length(feature_rank) / nbin))
  )
  names(feature_bin) <- rownames(normalized_matrix)

  control_sets <- lapply(markers, function(marker) {
    pool <- setdiff(
      names(feature_bin)[feature_bin == feature_bin[marker]],
      markers
    )
    if (length(pool) == 0) {
      stop("No matched control feature available for marker: ", marker)
    }
    sample(pool, min(control_per_marker, length(pool)), replace = FALSE)
  })

  list(
    markers = markers,
    controls = unique(unlist(control_sets, use.names = FALSE)),
    nbin = nbin,
    control_per_marker = control_per_marker
  )
}

apply_module_score <- function(normalized_matrix, fitted_score) {
  marker_mean <- Matrix::colMeans(
    normalized_matrix[fitted_score$markers, , drop = FALSE]
  )
  control_mean <- Matrix::colMeans(
    normalized_matrix[fitted_score$controls, , drop = FALSE]
  )
  marker_mean - control_mean
}

# All selection metrics are computed on the same evaluation-cell universe.
# Conditional clustering metrics are reported separately and must not be used
# for direct comparisons when retained cell sets differ.
evaluate_selection <- function(method_name, selected_cells, refined_obj,
                               true_labels, rare_group, evaluation_cells,
                               threshold = NA_real_) {
  selected_cells <- intersect(selected_cells, evaluation_cells)
  truth_binary <- ifelse(true_labels[evaluation_cells] == rare_group,
                         "target", "background")
  prediction_binary <- ifelse(evaluation_cells %in% selected_cells,
                              "selected", "not_selected")

  tp <- sum(truth_binary == "target" & prediction_binary == "selected")
  fp <- sum(truth_binary == "background" & prediction_binary == "selected")
  fn <- sum(truth_binary == "target" & prediction_binary == "not_selected")

  precision <- if ((tp + fp) == 0) NA_real_ else tp / (tp + fp)
  recall <- if ((tp + fn) == 0) NA_real_ else tp / (tp + fn)
  f1 <- if (is.na(precision) || is.na(recall) || (precision + recall) == 0) {
    NA_real_
  } else {
    2 * precision * recall / (precision + recall)
  }

  selection_ari <- adjustedRandIndex(truth_binary, prediction_binary)
  selection_nmi <- safe_nmi(truth_binary, prediction_binary)

  conditional_ari <- NA_real_
  conditional_nmi <- NA_real_
  n_refined_clusters <- NA_integer_

  if (!is.null(refined_obj) && length(selected_cells) >= 20) {
    common <- intersect(selected_cells, colnames(refined_obj))
    conditional_truth <- as.character(true_labels[common])
    conditional_prediction <- as.character(Idents(refined_obj)[common])
    n_refined_clusters <- length(unique(conditional_prediction))

    if (length(unique(conditional_truth)) >= 2 && n_refined_clusters >= 2) {
      conditional_ari <- adjustedRandIndex(
        conditional_truth,
        conditional_prediction
      )
      conditional_nmi <- safe_nmi(
        conditional_truth,
        conditional_prediction
      )
    }
  }

  data.frame(
    method = method_name,
    selection_ari = selection_ari,
    selection_nmi = selection_nmi,
    conditional_ari = conditional_ari,
    conditional_nmi = conditional_nmi,
    evaluation_cells = length(evaluation_cells),
    retained_cells = length(selected_cells),
    retained_fraction = length(selected_cells) / length(evaluation_cells),
    n_refined_clusters = n_refined_clusters,
    rare_precision = precision,
    rare_recall = recall,
    rare_f1 = f1,
    threshold = threshold,
    stringsAsFactors = FALSE
  )
}

run_one_scenario <- function(cfg_row) {
  rare_fraction <- cfg_row$rare_fraction
  de_prob <- cfg_row$de_prob
  replicate_id <- cfg_row$replicate_id
  local_seed <- 100000L +
    as.integer(rare_fraction * 10000) +
    as.integer(de_prob * 1000) +
    replicate_id

  sim <- splatSimulate(
    method = "groups",
    group.prob = c(1 - rare_fraction, rare_fraction),
    nGenes = 4000,
    batchCells = 3000,
    de.prob = de_prob,
    de.facLoc = 0.2,
    de.facScale = 0.35,
    dropout.type = "experiment",
    seed = local_seed,
    verbose = FALSE
  )

  count_matrix <- counts(sim)
  true_labels <- as.character(colData(sim)$Group)
  cell_names <- paste0("cell_", seq_len(ncol(count_matrix)))
  colnames(count_matrix) <- cell_names
  names(true_labels) <- cell_names

  rare_group <- names(sort(table(true_labels), decreasing = FALSE))[1]
  partitions <- stratified_split(
    true_labels,
    train_fraction = 0.5,
    seed = local_seed + 1L
  )

  marker_panel <- derive_confirmatory_markers(
    count_matrix,
    true_labels,
    partitions$train,
    rare_group,
    n_markers = 20
  )
  strict_markers <- head(marker_panel, 8)
  loose_markers <- head(marker_panel, 15)

  full_obj <- CreateSeuratObject(counts = count_matrix)
  full_obj <- NormalizeData(
    full_obj,
    normalization.method = "CLR",
    margin = 1,
    verbose = FALSE
  )
  normalized_matrix <- GetAssayData(full_obj, assay = "RNA", layer = "data")
  confirmatory_score_model <- fit_module_score(
    normalized_matrix,
    strict_markers,
    partitions$train,
    nbin = 10,
    control_per_marker = 100,
    seed = local_seed + 2L
  )
  confirmatory_score <- apply_module_score(
    normalized_matrix,
    confirmatory_score_model
  )

  # Standard Seurat comparator: global clustering followed by cluster-level
  # annotation using the same independent confirmatory marker panel.
  baseline_eval <- subset(full_obj, cells = partitions$evaluation)
  baseline_eval <- run_cluster(baseline_eval, resolution = 0.8)
  baseline_eval$annotation_score <- confirmatory_score[partitions$evaluation]
  cluster_scores <- tapply(
    baseline_eval$annotation_score,
    as.character(Idents(baseline_eval)),
    mean
  )
  annotated_cluster <- names(which.max(cluster_scores))
  baseline_selected <- colnames(baseline_eval)[
    as.character(Idents(baseline_eval)) == annotated_cluster
  ]

  baseline_result <- evaluate_selection(
    "seurat_cluster_annotation",
    baseline_selected,
    baseline_eval,
    true_labels,
    rare_group,
    partitions$evaluation
  )

  # Loose cell-level target refinement: at least one marker detected.
  loose_counts <- count_matrix[loose_markers, partitions$evaluation, drop = FALSE]
  loose_cells <- partitions$evaluation[colSums(loose_counts > 0) >= 1]
  loose_obj <- if (length(loose_cells) >= 50) {
    run_cluster(subset(full_obj, cells = loose_cells), resolution = 0.5)
  } else {
    NULL
  }
  loose_result <- evaluate_selection(
    "marker_guided_loose",
    loose_cells,
    loose_obj,
    true_labels,
    rare_group,
    partitions$evaluation
  )

  # Strict cell-level target refinement. The score threshold is calibrated in
  # the independent training partition and then applied to evaluation cells.
  strict_threshold <- unname(quantile(
    confirmatory_score[partitions$train],
    0.90,
    type = 7
  ))
  strict_cells <- partitions$evaluation[
    confirmatory_score[partitions$evaluation] > strict_threshold
  ]
  strict_obj <- if (length(strict_cells) >= 50) {
    run_cluster(subset(full_obj, cells = strict_cells), resolution = 0.4)
  } else {
    NULL
  }
  strict_result <- evaluate_selection(
    "marker_guided_strict",
    strict_cells,
    strict_obj,
    true_labels,
    rare_group,
    partitions$evaluation,
    threshold = strict_threshold
  )

  # Exploratory discovery--refinement. Stage 1 uses only training cells and no
  # ground-truth labels. Because the benchmark targets a rare population, the
  # smallest discovery cluster is the predeclared candidate-cluster rule.
  discovery_train <- run_cluster(
    subset(full_obj, cells = partitions$train),
    resolution = 0.8
  )
  cluster_sizes <- sort(table(Idents(discovery_train)), decreasing = FALSE)
  candidate_cluster <- names(cluster_sizes)[1]
  discovered_markers <- tryCatch({
    marker_table <- FindMarkers(
      discovery_train,
      ident.1 = candidate_cluster,
      min.pct = 0.05,
      logfc.threshold = 0.15,
      only.pos = TRUE,
      verbose = FALSE
    )
    fold_change_column <- intersect(
      c("avg_log2FC", "avg_logFC"),
      colnames(marker_table)
    )[1]
    if (is.na(fold_change_column)) {
      stop("FindMarkers output lacks an average log-fold-change column.")
    }
    head(
      rownames(marker_table[
        order(marker_table[[fold_change_column]], decreasing = TRUE),
        ,
        drop = FALSE
      ]),
      10
    )
  }, error = function(e) character(0))

  discovery_cells <- character(0)
  discovery_obj <- NULL
  discovery_threshold <- NA_real_

  if (length(discovered_markers) >= 3) {
    discovery_score_model <- fit_module_score(
      normalized_matrix,
      discovered_markers,
      partitions$train,
      nbin = 10,
      control_per_marker = 100,
      seed = local_seed + 3L
    )
    discovery_score <- apply_module_score(
      normalized_matrix,
      discovery_score_model
    )
    discovery_threshold <- unname(quantile(
      discovery_score[partitions$train],
      0.85,
      type = 7
    ))
    discovery_cells <- partitions$evaluation[
      discovery_score[partitions$evaluation] > discovery_threshold
    ]
    if (length(discovery_cells) >= 50) {
      discovery_obj <- run_cluster(
        subset(full_obj, cells = discovery_cells),
        resolution = 0.4
      )
    }
  }

  discovery_result <- evaluate_selection(
    "two_stage_discovery_refinement",
    discovery_cells,
    discovery_obj,
    true_labels,
    rare_group,
    partitions$evaluation,
    threshold = discovery_threshold
  )

  result <- rbind(
    baseline_result,
    loose_result,
    strict_result,
    discovery_result
  )
  result$rare_fraction <- rare_fraction
  result$de_prob <- de_prob
  result$replicate_id <- replicate_id
  result$training_cells <- length(partitions$train)
  result$rare_group <- rare_group
  result
}

all_results <- lapply(seq_len(nrow(scenarios)), function(i) {
  cfg <- scenarios[i, ]
  tryCatch(run_one_scenario(cfg), error = function(e) {
    message(
      "Scenario failed: rare=", cfg$rare_fraction,
      ", de_prob=", cfg$de_prob,
      ", replicate=", cfg$replicate_id,
      "; reason=", conditionMessage(e)
    )
    data.frame()
  })
})

all_results <- do.call(rbind, all_results)
if (is.null(all_results) || nrow(all_results) == 0) {
  stop("All robust benchmark scenarios failed.")
}

all_results <- all_results[
  order(
    all_results$method,
    all_results$rare_fraction,
    all_results$de_prob,
    all_results$replicate_id
  ),
]

metric_names <- c(
  "selection_ari", "selection_nmi",
  "rare_precision", "rare_recall", "rare_f1",
  "retained_fraction", "conditional_ari", "conditional_nmi"
)

summarize_metric <- function(metric_name, df) {
  rows <- lapply(sort(unique(df$method)), function(method_name) {
    values <- df[df$method == method_name, metric_name]
    values <- values[!is.na(values)]
    n <- length(values)
    mean_value <- if (n > 0) mean(values) else NA_real_
    sd_value <- if (n > 1) sd(values) else NA_real_
    se_value <- if (n > 1) sd_value / sqrt(n) else NA_real_
    critical_value <- if (n > 1) qt(0.975, df = n - 1) else NA_real_

    data.frame(
      method = method_name,
      metric = metric_name,
      mean = mean_value,
      sd = sd_value,
      n = n,
      se = se_value,
      ci95_low = if (n > 1) mean_value - critical_value * se_value else NA_real_,
      ci95_high = if (n > 1) mean_value + critical_value * se_value else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

summary_long <- do.call(
  rbind,
  lapply(metric_names, summarize_metric, df = all_results)
)

benchmark_design <- data.frame(
  field = c(
    "scenario_grid", "replicates", "cells_per_scenario",
    "normalization", "evaluation_universe", "confirmatory_markers",
    "score_controls", "baseline_definition", "discovery_candidate_rule"
  ),
  value = c(
    "rare_fraction 0.02/0.05/0.10 x de_prob 0.05/0.10/0.20",
    "3 per grid point (27 datasets)",
    "3000",
    "CLR, margin=1",
    "same held-out evaluation cells for all selection metrics",
    "learned from training cells using ground truth; evaluation cells excluded",
    "expression bins and matched controls fitted on training cells only",
    "Seurat clustering followed by highest mean marker-score cluster annotation",
    "smallest Stage-1 cluster; predeclared rare-population assumption"
  ),
  stringsAsFactors = FALSE
)

write.csv(
  all_results,
  "outputs/tables/robust_benchmark_per_run.csv",
  row.names = FALSE
)
write.csv(
  summary_long,
  "outputs/tables/robust_benchmark_summary.csv",
  row.names = FALSE
)
write.csv(
  benchmark_design,
  "outputs/tables/robust_benchmark_design.csv",
  row.names = FALSE
)

# Only full-universe selection ARI/NMI are used for cross-method figures.
ari_nmi_plot_df <- rbind(
  data.frame(
    method = all_results$method,
    metric = "Selection ARI",
    score = all_results$selection_ari
  ),
  data.frame(
    method = all_results$method,
    metric = "Selection NMI",
    score = all_results$selection_nmi
  )
)
ari_nmi_plot_df <- ari_nmi_plot_df[!is.na(ari_nmi_plot_df$score), ]

p_ari <- ggplot(
  ari_nmi_plot_df,
  aes(x = method, y = score, fill = metric)
) +
  geom_boxplot(alpha = 0.75, outlier.alpha = 0.35) +
  scale_fill_manual(values = c(
    "Selection ARI" = "#21918c",
    "Selection NMI" = "#fde724"
  )) +
  labs(
    title = "Target-population selection on a common evaluation universe",
    subtitle = "27 synthetic datasets; evaluation cells excluded from marker discovery",
    x = "Method",
    y = "Score"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1, face = "bold"),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

ggsave(
  "outputs/figures/fig15_robust_selection_ari_nmi.png",
  p_ari,
  width = 11,
  height = 6,
  dpi = 300
)
ggsave(
  "outputs/figures/fig15_robust_selection_ari_nmi.pdf",
  p_ari,
  width = 11,
  height = 6,
  device = cairo_pdf
)

pr_df <- all_results[
  !is.na(all_results$rare_precision) & !is.na(all_results$rare_recall),
]
p_pr <- ggplot(
  pr_df,
  aes(x = rare_recall, y = rare_precision, color = method)
) +
  geom_point(alpha = 0.65, size = 2.5) +
  labs(
    title = "Rare-population retrieval on held-out cells",
    subtitle = "Each point represents one synthetic scenario replicate",
    x = "Recall",
    y = "Precision",
    color = "Method"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

ggsave(
  "outputs/figures/fig16_rare_population_precision_recall.png",
  p_pr,
  width = 9,
  height = 6,
  dpi = 300
)
ggsave(
  "outputs/figures/fig16_rare_population_precision_recall.pdf",
  p_pr,
  width = 9,
  height = 6,
  device = cairo_pdf
)

message("Robust benchmark completed. Use selection_ari/selection_nmi for cross-method comparisons.")
message("Conditional metrics are descriptive only because retained cell sets differ.")
