library(splatter)
library(Seurat)
library(mclust)

set.seed(42)

sim <- splatSimulate(
  method = "groups",
  group.prob = c(0.9, 0.1),
  nGenes = 5000,
  batchCells = 4000,
  de.prob = 0.2
)

counts <- counts(sim)

meta <- colData(sim)
print(colnames(meta))

true_labels <- meta$Group

# nomes consistentes
cell_names <- paste0("cell_", 1:ncol(counts))
colnames(counts) <- cell_names
names(true_labels) <- cell_names

obj <- CreateSeuratObject(counts)

# pipeline baseline
baseline <- NormalizeData(obj)
baseline <- FindVariableFeatures(baseline)
baseline <- ScaleData(baseline)
baseline <- RunPCA(baseline)
baseline <- FindNeighbors(baseline)
baseline <- FindClusters(baseline)

predicted <- Idents(baseline)

common <- intersect(names(true_labels), names(predicted))

ari <- adjustedRandIndex(
  true_labels[common],
  predicted[common]
)

# Save results
dir.create("outputs/tables", showWarnings = FALSE)
simulation_results <- data.frame(
  metric = "adjusted_rand_index",
  value = ari,
  n_cells = ncol(baseline),
  n_clusters = length(unique(Idents(baseline)))
)

write.csv(simulation_results, "outputs/tables/simulation_validation.csv", row.names = FALSE)

print(paste("ARI:", round(ari, 4)))
print(paste("Results saved to: outputs/tables/simulation_validation.csv"))