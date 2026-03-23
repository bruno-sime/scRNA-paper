library(Seurat)

baseline <- readRDS("outputs/rds/baseline.rds")
loose <- readRDS("outputs/rds/loose.rds")
strict <- readRDS("outputs/rds/strict.rds")

summary <- data.frame(
  method=c("baseline","loose","strict"),
  cells=c(ncol(baseline), ncol(loose), ncol(strict)),
  clusters=c(length(unique(Idents(baseline))),
             length(unique(Idents(loose))),
             length(unique(Idents(strict))))
)

write.csv(summary, "outputs/tables/final_summary.csv", row.names=FALSE)