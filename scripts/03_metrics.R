library(Seurat)

# Helper functions
calc_basic_stats <- function(obj) {
  return(data.frame(
    cells = ncol(obj),
    clusters = length(unique(Idents(obj)))
  ))
}

calc_marker_count <- function(obj) {
  markers <- FindAllMarkers(obj, only.pos = TRUE)
  return(length(unique(markers$gene)))
}

calc_entropy <- function(obj) {
  tbl <- table(Idents(obj))
  prob <- tbl / sum(tbl)
  return(-sum(prob * log(prob)))
}

baseline <- readRDS("outputs/rds/baseline.rds")
loose <- readRDS("outputs/rds/loose.rds")
strict <- readRDS("outputs/rds/strict.rds")

dir.create("outputs/tables", showWarnings = FALSE)

baseline <- JoinLayers(baseline)
loose <- JoinLayers(loose)
strict <- JoinLayers(strict)

df <- rbind(
  cbind(method="baseline", calc_basic_stats(baseline)),
  cbind(method="loose", calc_basic_stats(loose)),
  cbind(method="strict", calc_basic_stats(strict))
)

df$markers <- c(calc_marker_count(baseline),
                calc_marker_count(loose),
                calc_marker_count(strict))

df$entropy <- c(calc_entropy(baseline),
                calc_entropy(loose),
                calc_entropy(strict))

write.csv(df, "outputs/tables/summary_metrics.csv", row.names = FALSE)
