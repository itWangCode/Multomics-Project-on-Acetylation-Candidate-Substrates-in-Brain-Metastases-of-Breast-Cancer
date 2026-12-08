# =============================================================================
# 10_scRNA_00_check.R —— 单细胞输入文件核对（只读，不改数据）
# 用途：确认注释与 count 矩阵的细胞 ID 完全一致、行/列维度和读取耗时。
# 输出：仅控制台日志，无文件写出。
# =============================================================================
suppressPackageStartupMessages(library(data.table))
PROJ <- "d:/AAA生信课程/论文复现/016"

checks <- list(
  SMC = list(
    ann = file.path(PROJ, "data/GEO/GSE132465/GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz"),
    mat = file.path(PROJ, "data/GEO/GSE132465/GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz")
  ),
  KUL = list(
    ann = file.path(PROJ, "data/GEO/GSE144735/GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz"),
    mat = file.path(PROJ, "data/GEO/GSE144735/GSE144735_processed_KUL3_CRC_10X_raw_UMI_count_matrix.txt.gz")
  )
)

for (nm in names(checks)) {
  a <- fread(checks[[nm]]$ann, data.table = FALSE)
  h <- names(fread(checks[[nm]]$mat, nrows = 0))
  cat("===", nm, "===\n")
  cat("ann rows:", nrow(a), " unique:", length(unique(a$Index)), "\n")
  cat("matrix cols:", length(h), " first:", h[1], "\n")
  cat("all ann in header:", all(a$Index %in% h), "\n")
  cat("all header in ann:", all(h[-1] %in% a$Index), "\n")
  tumor <- a[a$Class == "Tumor", ]
  cat("tumor cells:", nrow(tumor), " tumor samples:", length(unique(tumor$Sample)), "\n")
  tt <- system.time(d <- fread(checks[[nm]]$mat,
                               select = c("Index", tumor$Index[1:min(2000, nrow(tumor))]),
                               data.table = FALSE))
  cat("read 2000 cols time (s):", tt[3], " dim:", paste(dim(d), collapse = "x"), "\n\n")
}
