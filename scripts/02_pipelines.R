library(Seurat)

all.cells <- readRDS("outputs/rds/all_cells.rds")

# ===== BASELINE =====
baseline <- all.cells

baseline <- FindVariableFeatures(baseline, nfeatures = 5000)
baseline <- ScaleData(baseline)

baseline <- RunPCA(baseline, npcs = 30)
baseline <- FindNeighbors(baseline, dims = 1:15)
baseline <- FindClusters(baseline)

baseline <- RunUMAP(baseline, dims = 1:15)

saveRDS(baseline, "outputs/rds/baseline.rds")

# ===== LOOSE =====
subset_loose <- subset(all.cells,
                       subset = MFAP4 > 0 |
                         mfap4.1 > 0 |
                         mfap4.2 > 0 |
                         mfap4.4 > 0 |
                         mfap4.10 > 0 |
                         mpeg1.1 > 0 |
                         mpeg1.3 > 0)

subset_loose <- FindVariableFeatures(subset_loose, nfeatures = 5000)
subset_loose <- ScaleData(subset_loose)

subset_loose <- RunPCA(subset_loose, npcs = 30)
subset_loose <- FindNeighbors(subset_loose, dims = 1:15)
subset_loose <- FindClusters(subset_loose)

subset_loose <- RunUMAP(subset_loose, dims = 1:15)

saveRDS(subset_loose, "outputs/rds/loose.rds")

# ===== STRICT =====
markers <- c("MFAP4", "mfap4.1", "mfap4.2", "mfap4.4", "mfap4.10")
markers <- markers[markers %in% rownames(all.cells)]

if (length(markers) < 5) {
  warning("Some marker genes not found in dataset. Using: ", paste(markers, collapse=", "))
}

all.cells <- AddModuleScore(all.cells,
                            features = list(markers),
                            name = "score",
                            nbin = 10)

all.cells$score <- all.cells$score1
threshold <- quantile(all.cells$score, 0.9)

subset_strict <- subset(all.cells, subset = score > threshold)

subset_strict <- FindVariableFeatures(subset_strict)
subset_strict <- ScaleData(subset_strict)

subset_strict <- RunPCA(subset_strict, npcs = 30)
subset_strict <- FindNeighbors(subset_strict, dims = 1:15)
subset_strict <- FindClusters(subset_strict)

subset_strict <- RunUMAP(subset_strict, dims = 1:15)

saveRDS(subset_strict, "outputs/rds/strict.rds")
