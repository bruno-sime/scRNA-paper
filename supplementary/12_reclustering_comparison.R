#!/usr/bin/env Rscript
# Matched comparison between MAGRID loose refinement and conventional
# reclustering of the baseline compartments that contain most loose cells.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})
set.seed(42)

baseline_path <- "outputs/rds/baseline.rds"
loose_path <- "outputs/rds/loose.rds"
out_dir <- "outputs/reviewer_reclustering"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

baseline <- readRDS(baseline_path)
loose_original <- readRDS(loose_path)

read_counts <- function(object) {
  ls <- SeuratObject::Layers(object, assay = "RNA", search = "^counts")
  if (length(ls) == 1L) return(SeuratObject::LayerData(object, assay = "RNA", layer = ls[1]))
  joined <- SeuratObject::JoinLayers(object, assay = "RNA", layers = "counts", new = "review_counts")
  SeuratObject::LayerData(joined, assay = "RNA", layer = "review_counts")
}

counts <- read_counts(baseline)
metadata <- baseline@meta.data[colnames(counts), , drop = FALSE]
baseline_id <- as.character(Idents(baseline)[colnames(counts)])
names(baseline_id) <- colnames(counts)

target <- c("MFAP4", "mfap4.1", "mfap4.2", "mfap4.4", "mfap4.10", "mpeg1.1", "mpeg1.3")
negative <- c("myl7", "tnnt2a")

marker_by_cluster <- do.call(rbind, lapply(sort(unique(baseline_id)), function(cl) {
  cells <- names(baseline_id)[baseline_id == cl]
  do.call(rbind, lapply(c(target, negative), function(g) {
    present <- g %in% rownames(counts)
    n <- if (present) sum(counts[g, cells] > 0) else NA_integer_
    data.frame(cluster = cl, marker = g,
               role = if (g %in% target) "target" else "negative",
               n_cells = length(cells), n_detected = n,
               detection_fraction = if (present) n / length(cells) else NA_real_)
  }))
}))
write.csv(marker_by_cluster, file.path(out_dir, "baseline_marker_support_by_cluster.csv"), row.names = FALSE)

run_matched <- function(cells, label, resolution = 0.5) {
  cells <- intersect(cells, colnames(counts))
  if (length(cells) < 30L) stop(label, " has fewer than 30 cells.")
  obj <- CreateSeuratObject(counts = counts[, cells, drop = FALSE],
                            meta.data = metadata[cells, , drop = FALSE],
                            project = label)
  obj <- NormalizeData(obj, normalization.method = "CLR", margin = 1, verbose = FALSE)
  nf <- min(5000L, nrow(obj) - 1L)
  obj <- FindVariableFeatures(obj, nfeatures = nf, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  npcs <- min(30L, ncol(obj) - 1L, length(VariableFeatures(obj)) - 1L)
  obj <- RunPCA(obj, npcs = npcs, verbose = FALSE)
  dims <- seq_len(min(15L, npcs))
  obj <- FindNeighbors(obj, dims = dims, verbose = FALSE)
  obj <- FindClusters(obj, resolution = resolution, random.seed = 42, verbose = FALSE)
  obj <- RunUMAP(obj, dims = dims, seed.use = 42, verbose = FALSE)
  obj
}

loose_cells <- colnames(loose_original)
cells15 <- names(baseline_id)[baseline_id == "15"]
cells23 <- names(baseline_id)[baseline_id == "23"]

objects <- list(
  magrid_loose = run_matched(loose_cells, "magrid_loose"),
  baseline_cluster15 = run_matched(cells15, "baseline_cluster15"),
  baseline_cluster23 = run_matched(cells23, "baseline_cluster23"),
  baseline_clusters15_23 = run_matched(c(cells15, cells23), "baseline_clusters15_23")
)

for (nm in names(objects)) saveRDS(objects[[nm]], file.path(out_dir, paste0(nm, ".rds")))

entropy <- function(x) {
  p <- prop.table(table(x)); -sum(p * log(p))
}

silhouette_mean <- function(obj) {
  if (!requireNamespace("cluster", quietly = TRUE)) return(NA_real_)
  labs <- as.integer(factor(Idents(obj)))
  if (length(unique(labs)) < 2L) return(NA_real_)
  emb <- Embeddings(obj, "pca")[, seq_len(min(15L, ncol(Embeddings(obj, "pca")))), drop = FALSE]
  mean(cluster::silhouette(labs, stats::dist(emb))[, "sil_width"])
}

summary_table <- do.call(rbind, lapply(names(objects), function(nm) {
  o <- objects[[nm]]
  data.frame(method = nm, cells = ncol(o), clusters = length(unique(Idents(o))),
             cluster_entropy = entropy(Idents(o)), mean_silhouette = silhouette_mean(o))
}))
write.csv(summary_table, file.path(out_dir, "matched_reclustering_summary.csv"), row.names = FALSE)

ari <- function(a, b) {
  if (!requireNamespace("mclust", quietly = TRUE)) return(NA_real_)
  mclust::adjustedRandIndex(a, b)
}
nmi <- function(a, b) {
  tab <- table(a, b); n <- sum(tab); pa <- rowSums(tab) / n; pb <- colSums(tab) / n
  nz <- which(tab > 0, arr.ind = TRUE)
  mi <- sum((tab[nz] / n) * log((tab[nz] / n) / (pa[nz[,1]] * pb[nz[,2]])))
  ha <- -sum(pa[pa > 0] * log(pa[pa > 0])); hb <- -sum(pb[pb > 0] * log(pb[pb > 0]))
  if (ha + hb == 0) NA_real_ else 2 * mi / (ha + hb)
}

compare <- function(ref_name) {
  a <- objects$magrid_loose; b <- objects[[ref_name]]
  common <- intersect(colnames(a), colnames(b))
  la <- as.character(Idents(a)[common]); lb <- as.character(Idents(b)[common])
  write.csv(as.data.frame.matrix(table(magrid_loose = la, conventional = lb)),
            file.path(out_dir, paste0("contingency_", ref_name, ".csv")))
  data.frame(comparison = paste("magrid_loose_vs", ref_name, sep = "_"),
             common_cells = length(common), ARI = ari(la, lb), NMI = nmi(la, lb))
}
agreement <- rbind(compare("baseline_cluster15"), compare("baseline_cluster23"),
                   compare("baseline_clusters15_23"))
write.csv(agreement, file.path(out_dir, "partition_agreement_common_cells.csv"), row.names = FALSE)

marker_summary <- do.call(rbind, lapply(names(objects), function(nm) {
  o <- objects[[nm]]
  mk <- tryCatch(FindAllMarkers(o, only.pos = TRUE, verbose = FALSE), error = function(e) NULL)
  if (is.null(mk)) return(data.frame(method = nm, unique_markers = NA_integer_))
  write.csv(mk, file.path(out_dir, paste0("markers_", nm, ".csv")), row.names = FALSE)
  data.frame(method = nm, unique_markers = length(unique(mk$gene)))
}))
write.csv(marker_summary, file.path(out_dir, "marker_count_summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
message("Reclustering comparison written to ", out_dir)
