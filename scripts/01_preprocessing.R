library(Seurat)
library(future)
library(SeuratWrappers)

set.seed(42)
plan("multicore", workers = 20)

dir.create("outputs", showWarnings = FALSE)
dir.create("outputs/rds", recursive = TRUE)

cells_7dpi <- ReadAlevin("data/raw/zebrafish/7DPI/alevin/quants_mat.gz")
cells_13dpi <- ReadAlevin("data/raw/zebrafish/13DPI/alevin/quants_mat.gz")
cells_21dpi <- ReadAlevin("data/raw/zebrafish/21DPI/alevin/quants_mat.gz")

cells_7dpi$orig.ident <- "7DPI"
cells_13dpi$orig.ident <- "13DPI"
cells_21dpi$orig.ident <- "21DPI"

all.cells <- merge(cells_7dpi,
                   y = list(cells_13dpi, cells_21dpi),
                   add.cell.ids = c("7DPI","13DPI","21DPI"))

all.cells[["percent.mt"]] <- PercentageFeatureSet(all.cells, pattern="^mt-")

all.cells <- subset(all.cells,
                    subset = nFeature_RNA > 50)

all.cells <- NormalizeData(all.cells,
                           normalization.method = "CLR",
                           margin = 1)

saveRDS(all.cells, "outputs/rds/all_cells.rds")