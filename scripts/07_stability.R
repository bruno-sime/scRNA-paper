library(Seurat)

baseline <- readRDS("outputs/rds/baseline.rds")

set.seed(42)

stability_results <- data.frame(
  iteration = integer(),
  n_clusters = integer()
)

for (i in 1:10) {
  sampled <- sample(colnames(baseline),
                    size = 0.8 * ncol(baseline))
  
  obj <- subset(baseline, cells = sampled)
  obj <- FindNeighbors(obj)
  obj <- FindClusters(obj)
  
  stability_results <- rbind(stability_results,
                             data.frame(iteration = i,
                                        n_clusters = length(unique(Idents(obj)))))
}

write.csv(stability_results, "outputs/tables/stability.csv", row.names = FALSE)