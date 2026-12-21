#!/usr/bin/env Rscript
# Cell-calling-aware QC sensitivity, v2.
# Requires barcode-rank inflections for both total counts and detected features,
# then applies sample-aware MAD filters. Includes sanity checks against
# mitochondrial-only droplets.

suppressPackageStartupMessages({library(Seurat); library(Matrix)})
if (!requireNamespace("DropletUtils", quietly = TRUE)) stop("Install DropletUtils first.")
set.seed(42)

out_dir <- "outputs/reviewer_qc_cellcalling_v2"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
paths <- c(`7DPI`="data/raw/zebrafish/7DPI/alevin/quants_mat.gz",
           `13DPI`="data/raw/zebrafish/13DPI/alevin/quants_mat.gz",
           `21DPI`="data/raw/zebrafish/21DPI/alevin/quants_mat.gz")
if (any(!file.exists(paths))) stop("Raw Alevin matrices are missing.")

layer_counts <- function(o) {
  z <- SeuratObject::Layers(o, assay="RNA", search="^counts")
  if (length(z)!=1L) stop("Expected one counts layer per unmerged sample.")
  SeuratObject::LayerData(o, assay="RNA", layer=z[1])
}
lower3 <- function(x) {
  z <- log10(x+1); max(0, 10^(median(z)-3*mad(z, constant=1.4826))-1)
}
upper3 <- function(x) min(100, median(x)+3*mad(x, constant=1.4826))

objs <- list(); rows <- list(); classes <- list()
for (s in names(paths)) {
  o <- SeuratWrappers::ReadAlevin(paths[[s]]); o$orig.ident <- s
  o[["percent.mt"]] <- PercentageFeatureSet(o, pattern="^mt-")
  cnt <- layer_counts(o); md <- o@meta.data[colnames(cnt),,drop=FALSE]

  count_rank <- DropletUtils::barcodeRanks(cnt)
  # On a binary sparse matrix, barcode totals equal the number of detected genes.
  feature_rank <- DropletUtils::barcodeRanks(cnt > 0)
  count_inf <- S4Vectors::metadata(count_rank)$inflection
  feature_inf <- S4Vectors::metadata(feature_rank)$inflection
  count_knee <- S4Vectors::metadata(count_rank)$knee
  feature_knee <- S4Vectors::metadata(feature_rank)$knee
  if (!all(is.finite(c(count_inf, feature_inf)))) stop("Missing rank inflection for ",s)

  candidate <- md$nCount_RNA >= count_inf & md$nFeature_RNA >= feature_inf
  if (sum(candidate)<100L) stop("Too few candidates for ",s)
  fcut <- lower3(md$nFeature_RNA[candidate]); ccut <- lower3(md$nCount_RNA[candidate])
  mtcut <- upper3(md$percent.mt[candidate])
  keep <- candidate & md$nFeature_RNA>fcut & md$nCount_RNA>ccut & md$percent.mt<mtcut
  original <- md$nFeature_RNA>50

  # Scientific sanity gates: fail visibly instead of exporting implausible cells.
  if (median(md$nFeature_RNA[keep]) <= 10) stop("Implausibly low feature median for ",s)
  if (median(md$percent.mt[keep]) >= 50) stop("Adaptive set is mitochondrial-dominated for ",s)
  if (mean(md$percent.mt[keep] >= 80) > 0.05) stop("More than 5% mitochondrial-only barcodes for ",s)

  rows[[s]] <- data.frame(sample=s, raw_barcodes=ncol(cnt),
                          count_knee=count_knee, count_inflection=count_inf,
                          feature_knee=feature_knee, feature_inflection=feature_inf,
                          candidate_barcodes=sum(candidate), lower_nFeature_3MAD=fcut,
                          lower_nCount_3MAD=ccut, upper_percent_mt_3MAD=mtcut,
                          original_cells=sum(original), adaptive_cells=sum(keep),
                          overlap=sum(original&keep), original_only=sum(original&!keep),
                          adaptive_only=sum(!original&keep), median_adaptive_nFeature=median(md$nFeature_RNA[keep]),
                          median_adaptive_percent_mt=median(md$percent.mt[keep]))
  classes[[s]] <- data.frame(cell=paste0(s,"_",colnames(cnt)),sample=s,
                             nFeature=md$nFeature_RNA,nCount=md$nCount_RNA,percent_mt=md$percent.mt,
                             barcode_candidate=candidate,keep_original=original,keep_adaptive=keep)
  objs[[s]] <- subset(o,cells=colnames(cnt)[keep])
}

write.csv(do.call(rbind,rows),file.path(out_dir,"qc_v2_thresholds_and_retention.csv"),row.names=FALSE)
write.csv(do.call(rbind,classes),file.path(out_dir,"qc_v2_cell_classification.csv"),row.names=FALSE)

adaptive <- merge(objs[[1]],y=objs[-1],add.cell.ids=names(objs))
adaptive <- NormalizeData(adaptive,normalization.method="CLR",margin=1,verbose=FALSE)
adaptive <- FindVariableFeatures(adaptive,nfeatures=min(5000L,nrow(adaptive)-1L),verbose=FALSE)
adaptive <- ScaleData(adaptive,verbose=FALSE)
adaptive <- RunPCA(adaptive,npcs=30,verbose=FALSE)
adaptive <- FindNeighbors(adaptive,dims=1:15,verbose=FALSE)
adaptive <- FindClusters(adaptive,random.seed=42,verbose=FALSE)
adaptive <- RunUMAP(adaptive,dims=1:15,seed.use=42,verbose=FALSE)
saveRDS(adaptive,file.path(out_dir,"baseline_adaptive_qc_v2.rds"))

original <- readRDS("outputs/rds/baseline.rds")
cmp <- data.frame(original_cells=ncol(original),adaptive_cells=ncol(adaptive),
                  shared_cells=length(intersect(colnames(original),colnames(adaptive))),
                  original_only=length(setdiff(colnames(original),colnames(adaptive))),
                  adaptive_only=length(setdiff(colnames(adaptive),colnames(original))),
                  original_clusters=length(unique(Idents(original))),adaptive_clusters=length(unique(Idents(adaptive))))
write.csv(cmp,file.path(out_dir,"qc_v2_pipeline_comparison.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out_dir,"session_info.txt"))
message("QC v2 written to ",out_dir)