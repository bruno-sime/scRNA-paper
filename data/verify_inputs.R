library(Seurat)
library(SeuratWrappers)
q=read.csv("qc_sensitivity/qc_v2_cell_classification.csv.gz")
for(s in c("7DPI","13DPI","21DPI")){
x=ReadAlevin(file.path("data/raw/zebrafish",s,"alevin/quants_mat.gz"))
b=paste0(s,"_",colnames(x))
y=q[match(b,q$cell),]
stopifnot(ncol(x)==sum(q$sample==s),!anyDuplicated(b),all(b==y$cell),all(x$nFeature_RNA==y$nFeature),all(abs(x$nCount_RNA-y$nCount)<1e-6),all((x$nFeature_RNA>50)==y$keep_original))
print(c(s,dim(x),sum(x$nFeature_RNA>50)))}
