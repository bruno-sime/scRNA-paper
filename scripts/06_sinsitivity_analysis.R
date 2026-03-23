library(Seurat)

all.cells <- readRDS("outputs/rds/all_cells.rds")

# NOTE: These markers are used specifically for sensitivity analysis
# They differ from the markers used in script 02 (section STRICT)
# This is intentional to explore robustness across different marker selections

markers <- c("MFAP4","mpeg1.1","csf1r")
markers <- markers[markers %in% rownames(all.cells)]

if (length(markers) < 3) {
  warning("Only ", length(markers), " out of 3 expected markers found: ", paste(markers, collapse=", "))
}

all.cells <- AddModuleScore(all.cells,
                            features=list(markers),
                            name="score",
                            nbin=10)

all.cells$score <- all.cells$score1

thresholds <- seq(quantile(all.cells$score,0.5),
                  quantile(all.cells$score,0.99),
                  length.out=20)

res <- data.frame()

for (t in thresholds) {
  subset_cells <- subset(all.cells, subset=score > t)
  
  res <- rbind(res, data.frame(
    threshold=t,
    n_cells=ncol(subset_cells)
  ))
}

dir.create("outputs/tables", showWarnings = FALSE)
write.csv(res, "outputs/tables/sensitivity.csv", row.names=FALSE)