#!/usr/bin/env Rscript
# Post-hoc diagnostics for the teacher's review. Does not filter or recluster cells.
# Usage: Rscript review_diagnostics.R baseline.rds branch.rds output_dir
#        [sample=orig.ident] [cluster=seurat_clusters]
#        [target=MFAP4,mfap4.1,mpeg1.1] [negative=myl7,tnnt2a]
#        [mt_pattern=^mt-]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0L) {
  args <- c(
    "outputs/rds/baseline.rds",
    "outputs/rds/loose.rds",
    "outputs/reviewer_diagnostics"
  )
} else if (length(args) < 3L) {
  stop("Usage: Rscript review_diagnostics.R baseline.rds branch.rds output_dir [key=value ...]", call. = FALSE)
}
if (!requireNamespace("Seurat", quietly = TRUE) || !requireNamespace("Matrix", quietly = TRUE)) {
  stop("Install Seurat and Matrix before running this diagnostic.", call. = FALSE)
}

opts <- list(
  sample = "orig.ident", cluster = "seurat_clusters",
  target = "MFAP4,mfap4.1,mfap4.2,mfap4.4,mfap4.10,mpeg1.1,mpeg1.3",
  negative = "myl7,tnnt2a", mt_pattern = "^mt-"
)
if (length(args) > 3L) {
  for (arg in args[-(1:3)]) {
    pair <- strsplit(arg, "=", fixed = TRUE)[[1]]
    if (length(pair) != 2L || !pair[1] %in% names(opts)) {
      stop("Invalid option: ", arg, call. = FALSE)
    }
    opts[[pair[1]]] <- pair[2]
  }
}

baseline <- readRDS(args[1])
branch <- readRDS(args[2])
if (!inherits(baseline, "Seurat") || !inherits(branch, "Seurat")) {
  stop("Both RDS inputs must contain Seurat objects.", call. = FALSE)
}
dir.create(args[3], recursive = TRUE, showWarnings = FALSE)
out <- function(name) file.path(args[3], name)

# Read either a single counts layer or the sample-specific counts.* layers
# created by merge() in Seurat v5. Joining is done only on the in-memory copy;
# the input RDS is never modified or overwritten.
read_rna_counts <- function(object) {
  count_layers <- SeuratObject::Layers(object, assay = "RNA", search = "^counts")
  if (length(count_layers) == 0L) {
    stop("No RNA counts layer was found.", call. = FALSE)
  }
  if (length(count_layers) == 1L) {
    return(SeuratObject::LayerData(object, assay = "RNA", layer = count_layers[1]))
  }

  message("Joining Seurat v5 count layers in memory: ", paste(count_layers, collapse = ", "))
  joined <- tryCatch(
    SeuratObject::JoinLayers(
      object = object,
      assay = "RNA",
      layers = "counts",
      new = "review_counts"
    ),
    error = function(e) stop(
      "Could not join Seurat v5 count layers: ", conditionMessage(e),
      call. = FALSE
    )
  )
  SeuratObject::LayerData(joined, assay = "RNA", layer = "review_counts")
}

counts <- read_rna_counts(baseline)
if (ncol(counts) == 0L || nrow(counts) == 0L) stop("RNA counts are empty.", call. = FALSE)
mt_features <- grep(opts$mt_pattern, rownames(counts), value = TRUE, ignore.case = TRUE)
if (length(mt_features) == 0L) {
  stop("No mitochondrial features matched mt_pattern; check gene annotation before QC.", call. = FALSE)
}
writeLines(mt_features, out("mitochondrial_features.txt"))

md <- baseline@meta.data[colnames(counts), , drop = FALSE]
if (!opts$sample %in% names(md)) stop("Missing sample metadata column: ", opts$sample, call. = FALSE)
md$cell <- colnames(counts)
md$sample <- as.character(md[[opts$sample]])
if (anyNA(md$sample) || any(md$sample == "")) stop("Sample labels are missing.", call. = FALSE)
md$baseline_cluster <- if (opts$cluster %in% names(md)) {
  as.character(md[[opts$cluster]])
} else {
  as.character(Seurat::Idents(baseline)[md$cell])
}
md$nFeature <- as.numeric(Matrix::colSums(counts > 0))
md$nCount <- as.numeric(Matrix::colSums(counts))
md$percent_mt <- ifelse(md$nCount > 0,
                        100 * as.numeric(Matrix::colSums(counts[mt_features, , drop = FALSE])) / md$nCount,
                        NA_real_)

branch_cells <- colnames(branch)
shared <- intersect(branch_cells, md$cell)
if (length(shared) == 0L) stop("No shared barcodes between baseline and branch.", call. = FALSE)
md$in_branch <- md$cell %in% shared
write.csv(data.frame(cell = setdiff(branch_cells, md$cell)),
          out("branch_barcodes_missing_from_baseline.csv"), row.names = FALSE)

# Exploratory robust cutoffs, by sample. NA indicates an underpowered or
# degenerate distribution; no cell is excluded by this script.
md$low_feature_flag <- FALSE
md$high_mt_flag <- FALSE
qc_rows <- lapply(split(seq_len(nrow(md)), md$sample), function(i) {
  log_features <- log10(md$nFeature[i] + 1)
  mt <- md$percent_mt[i]
  feature_mad <- stats::mad(log_features, constant = 1.4826, na.rm = TRUE)
  mt_mad <- stats::mad(mt, constant = 1.4826, na.rm = TRUE)
  feature_cut <- if (length(i) >= 20L && is.finite(feature_mad) && feature_mad > 0) {
    10^(stats::median(log_features) - 3 * feature_mad) - 1
  } else NA_real_
  mt_cut <- if (sum(is.finite(mt)) >= 20L && is.finite(mt_mad) && mt_mad > 0) {
    min(100, stats::median(mt, na.rm = TRUE) + 3 * mt_mad)
  } else NA_real_
  if (is.finite(feature_cut)) md$low_feature_flag[i] <<- md$nFeature[i] < feature_cut
  if (is.finite(mt_cut)) md$high_mt_flag[i] <<- md$percent_mt[i] > mt_cut
  data.frame(
    sample = md$sample[i[1]], n_cells = length(i),
    median_nFeature = stats::median(md$nFeature[i]),
    median_nCount = stats::median(md$nCount[i]),
    median_percent_mt = stats::median(mt, na.rm = TRUE),
    lower_nFeature_3MAD = feature_cut, upper_percent_mt_3MAD = mt_cut,
    n_nFeature_at_most_50 = sum(md$nFeature[i] <= 50),
    n_low_feature_flag = sum(md$low_feature_flag[i]),
    n_high_mt_flag = sum(md$high_mt_flag[i], na.rm = TRUE)
  )
})
write.csv(do.call(rbind, qc_rows), out("qc_by_sample.csv"), row.names = FALSE)

md$qc_flag <- md$low_feature_flag | md$high_mt_flag
cluster_rows <- lapply(split(seq_len(nrow(md)), md$baseline_cluster), function(i) {
  data.frame(
    baseline_cluster = md$baseline_cluster[i[1]], n_cells = length(i),
    n_in_branch = sum(md$in_branch[i]),
    median_nFeature = stats::median(md$nFeature[i]),
    median_percent_mt = stats::median(md$percent_mt[i], na.rm = TRUE),
    fraction_qc_flag = mean(md$qc_flag[i], na.rm = TRUE)
  )
})
write.csv(do.call(rbind, cluster_rows), out("qc_by_baseline_cluster.csv"), row.names = FALSE)

crosswalk <- do.call(rbind, lapply(split(seq_len(nrow(md)), md$baseline_cluster), function(i) {
  data.frame(
    baseline_cluster = md$baseline_cluster[i[1]],
    baseline_cells = length(i), branch_cells = sum(md$in_branch[i]),
    fraction_of_cluster_selected = mean(md$in_branch[i]),
    fraction_of_branch_from_cluster = sum(md$in_branch[i]) / length(shared)
  )
}))
write.csv(crosswalk, out("baseline_branch_crosswalk.csv"), row.names = FALSE)

branch_md <- branch@meta.data
branch_cluster <- if (opts$cluster %in% names(branch_md)) {
  as.character(branch_md[shared, opts$cluster])
} else {
  as.character(Seurat::Idents(branch)[shared])
}
cell_crosswalk <- data.frame(
  cell = shared, sample = md$sample[match(shared, md$cell)],
  baseline_cluster = md$baseline_cluster[match(shared, md$cell)],
  branch_cluster = branch_cluster,
  nFeature = md$nFeature[match(shared, md$cell)],
  nCount = md$nCount[match(shared, md$cell)],
  percent_mt = md$percent_mt[match(shared, md$cell)],
  qc_flag = md$qc_flag[match(shared, md$cell)]
)
write.csv(cell_crosswalk, out("cell_crosswalk.csv"), row.names = FALSE)

marker_groups <- list(
  target = unique(trimws(strsplit(opts$target, ",", fixed = TRUE)[[1]])),
  negative = unique(trimws(strsplit(opts$negative, ",", fixed = TRUE)[[1]]))
)
marker_rows <- list()
for (kind in names(marker_groups)) {
  for (gene in marker_groups[[kind]]) {
    for (sample_name in c("ALL", unique(md$sample))) {
      sample_idx <- if (sample_name == "ALL") seq_len(nrow(md)) else which(md$sample == sample_name)
      for (universe in c("baseline", "branch")) {
        idx <- if (universe == "baseline") sample_idx else sample_idx[md$in_branch[sample_idx]]
        present <- gene %in% rownames(counts)
        positive <- if (present && length(idx) > 0L) sum(counts[gene, idx] > 0) else NA_integer_
        marker_rows[[length(marker_rows) + 1L]] <- data.frame(
          marker = gene, role = kind, sample = sample_name, universe = universe,
          present_in_counts = present, n_cells = length(idx), n_detected = positive,
          detection_fraction = if (is.na(positive) || length(idx) == 0L) NA_real_ else positive / length(idx)
        )
      }
    }
  }
}
write.csv(do.call(rbind, marker_rows), out("marker_detection.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), out("session_info.txt"))
cat("Wrote diagnostics for", nrow(md), "baseline cells and", length(shared), "shared branch cells to", args[3], "\n")
