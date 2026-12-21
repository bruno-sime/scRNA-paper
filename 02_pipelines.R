library(Seurat)

set.seed(42)

all.cells <- readRDS("outputs/rds/all_cells.rds")
all.cells <- JoinLayers(all.cells)

dir.create("outputs/rds", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

# Marker panels used in the zebrafish confirmatory analysis.
loose_markers_requested <- c(
  "MFAP4", "mfap4.1", "mfap4.2", "mfap4.4", "mfap4.10",
  "mpeg1.1", "mpeg1.3"
)
strict_markers_requested <- c(
  "MFAP4", "mfap4.1", "mfap4.2", "mfap4.4", "mfap4.10"
)

loose_markers <- intersect(loose_markers_requested, rownames(all.cells))
strict_markers <- intersect(strict_markers_requested, rownames(all.cells))

if (length(loose_markers) == 0) {
  stop("None of the requested loose-panel markers were found.")
}
if (length(strict_markers) == 0) {
  stop("None of the requested strict-panel markers were found.")
}

# Every branch is reconstructed from its retained raw-count columns. CLR
# normalization and all downstream operations are therefore recomputed within
# the branch-specific cell universe.
run_analysis <- function(obj, resolution, nfeatures = 5000) {
  obj <- NormalizeData(
    obj,
    normalization.method = "CLR",
    margin = 1,
    verbose = FALSE
  )
  obj <- FindVariableFeatures(obj, nfeatures = nfeatures, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
  obj <- FindNeighbors(obj, dims = 1:15, verbose = FALSE)
  obj <- FindClusters(obj, resolution = resolution, verbose = FALSE)
  obj <- RunUMAP(obj, dims = 1:15, verbose = FALSE)
  obj
}

# Build a fresh Seurat object from an explicit set of raw-count columns. This
# prevents normalized values, variable features, graphs, or reductions from the
# master object from leaking into a refinement branch.
new_branch_from_counts <- function(master, cells) {
  count_matrix <- GetAssayData(master, assay = "RNA", layer = "counts")
  branch_metadata <- master[[]][cells, , drop = FALSE]
  CreateSeuratObject(
    counts = count_matrix[, cells, drop = FALSE],
    meta.data = branch_metadata,
    assay = "RNA"
  )
}

# ===== FULL-DATA BASELINE =====
baseline <- new_branch_from_counts(all.cells, colnames(all.cells))
baseline <- run_analysis(baseline, resolution = 0.8, nfeatures = 5000)
saveRDS(baseline, "outputs/rds/baseline.rds")

# ===== LOOSE TARGET-CELL REFINEMENT =====
# A cell is retained if at least one available loose-panel marker has a
# non-zero raw count. This is a union rule, not a percentile threshold.
raw_counts <- GetAssayData(all.cells, assay = "RNA", layer = "counts")
loose_detected <- colSums(raw_counts[loose_markers, , drop = FALSE] > 0)
loose_cells <- names(loose_detected)[loose_detected >= 1]

if (length(loose_cells) < 50) {
  stop("Loose refinement retained fewer than 50 cells.")
}

subset_loose <- new_branch_from_counts(all.cells, loose_cells)
subset_loose <- run_analysis(subset_loose, resolution = 0.5, nfeatures = 5000)
saveRDS(subset_loose, "outputs/rds/loose.rds")

# ===== STRICT TARGET-CELL REFINEMENT =====
# AddModuleScore computes the average normalized expression of the marker panel
# minus the average expression of matched control features drawn from nbin=10
# expression bins. The operating threshold is the empirical 90th percentile.
scored_cells <- AddModuleScore(
  all.cells,
  features = list(strict_markers),
  name = "strict_score",
  nbin = 10,
  search = FALSE
)
scored_cells$strict_score <- scored_cells$strict_score1
strict_threshold <- unname(quantile(scored_cells$strict_score, 0.90, type = 7))
strict_cells <- colnames(scored_cells)[scored_cells$strict_score > strict_threshold]

# Because the rule is strictly greater than the quantile, tied scores at the
# threshold can make the retained fraction smaller than 10%.
if (length(strict_cells) < 50) {
  stop("Strict refinement retained fewer than 50 cells.")
}

subset_strict <- new_branch_from_counts(scored_cells, strict_cells)
subset_strict <- run_analysis(subset_strict, resolution = 0.4, nfeatures = 5000)
saveRDS(subset_strict, "outputs/rds/strict.rds")

selection_definition <- data.frame(
  branch = c("baseline", "loose", "strict"),
  selection_rule = c(
    "all QC-passing cells",
    "raw count > 0 for at least one available loose-panel marker",
    "AddModuleScore > empirical 90th percentile"
  ),
  requested_markers = c(
    NA_character_,
    paste(loose_markers_requested, collapse = ";"),
    paste(strict_markers_requested, collapse = ";")
  ),
  available_markers = c(
    NA_character_,
    paste(loose_markers, collapse = ";"),
    paste(strict_markers, collapse = ";")
  ),
  score_nbin = c(NA_integer_, NA_integer_, 10L),
  threshold_quantile = c(NA_real_, NA_real_, 0.90),
  numeric_threshold = c(NA_real_, NA_real_, strict_threshold),
  retained_cells = c(ncol(baseline), ncol(subset_loose), ncol(subset_strict)),
  input_cells = ncol(all.cells),
  stringsAsFactors = FALSE
)

write.csv(
  selection_definition,
  "outputs/tables/selection_definition.csv",
  row.names = FALSE
)
