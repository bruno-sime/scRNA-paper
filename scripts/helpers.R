library(Seurat)
library(aricode)
library(mclust)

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