# 下载 TCGA 泛癌 MC3 体细胞突变 MAF（PanCanAtlas 公共文件）
suppressMessages(library(TCGAbiolinks))
source("scripts/00_common.R")
dir.create(file.path(DATA, "GDC_MAF"), recursive=TRUE, showWarnings=FALSE)
setwd(file.path(DATA, "GDC_MAF"))
maf <- getMC3MAF()
cat("rows:", nrow(maf), " cols:", ncol(maf), "\n")
cat("files:", paste(list.files(), collapse=", "), "\n")
