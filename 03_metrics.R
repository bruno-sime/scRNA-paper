library(Seurat)

calc_basic_stats <- function(obj) {
  data.frame(
    cells = ncol(obj),
    clusters = length(unique(Idents(obj)))
  )
}

calc_marker_count <- function(obj) {
  marker_table <- FindAllMarkers(
    obj,
    only.pos = TRUE,
    min.pct = 0.01,
    logfc.threshold = 0.10,
    test.use = "wilcox",
    verbose = FALSE
  )
  length(unique(marker_table$gene))
}

calc_entropy <- function(obj) {
  cluster_sizes <- table(Idents(obj))
  probabilities <- cluster_sizes / sum(cluster_sizes)
  -sum(probabilities * log(probabilities))
}

baseline <- JoinLayers(readRDS("outputs/rds/baseline.rds"))
loose <- JoinLayers(readRDS("outputs/rds/loose.rds"))
strict <- JoinLayers(readRDS("outputs/rds/strict.rds"))

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

summary_metrics <- rbind(
  cbind(method = "baseline", calc_basic_stats(baseline)),
  cbind(method = "loose", calc_basic_stats(loose)),
  cbind(method = "strict", calc_basic_stats(strict))
)

summary_metrics$unique_detected_markers <- c(
  calc_marker_count(baseline),
  calc_marker_count(loose),
  calc_marker_count(strict)
)
summary_metrics$cluster_size_entropy <- c(
  calc_entropy(baseline),
  calc_entropy(loose),
  calc_entropy(strict)
)
summary_metrics$normalization_method <- "CLR (margin=1), recomputed per branch"
summary_metrics$marker_test <- "Wilcoxon; only.pos=TRUE; min.pct=0.01; logfc.threshold=0.10"

# Cell count, cluster count, entropy, and number of detected markers are
# descriptive outputs. Because branches contain different cell sets, they are
# not interpreted as direct accuracy or specificity measures.
write.csv(
  summary_metrics,
  "outputs/tables/summary_metrics.csv",
  row.names = FALSE
)
