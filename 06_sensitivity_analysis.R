library(Seurat)

all.cells <- JoinLayers(readRDS("outputs/rds/all_cells.rds"))

# Use the same marker panel and score definition as the strict branch.
markers_requested <- c(
  "MFAP4", "mfap4.1", "mfap4.2", "mfap4.4", "mfap4.10"
)
markers <- intersect(markers_requested, rownames(all.cells))

if (length(markers) == 0) {
  stop("No strict-panel marker was found for sensitivity analysis.")
}

all.cells <- AddModuleScore(
  all.cells,
  features = list(markers),
  name = "strict_score",
  nbin = 10,
  search = FALSE
)
all.cells$strict_score <- all.cells$strict_score1

quantiles <- seq(0.50, 0.99, length.out = 20)
thresholds <- as.numeric(quantile(
  all.cells$strict_score,
  probs = quantiles,
  type = 7,
  names = FALSE
))

res <- do.call(rbind, lapply(seq_along(quantiles), function(i) {
  threshold <- thresholds[i]
  data.frame(
    quantile = quantiles[i],
    threshold = threshold,
    n_cells_strictly_above = sum(all.cells$strict_score > threshold),
    n_cells_equal_to_threshold = sum(all.cells$strict_score == threshold),
    retained_fraction = mean(all.cells$strict_score > threshold),
    stringsAsFactors = FALSE
  )
}))

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
write.csv(res, "outputs/tables/sensitivity.csv", row.names = FALSE)
