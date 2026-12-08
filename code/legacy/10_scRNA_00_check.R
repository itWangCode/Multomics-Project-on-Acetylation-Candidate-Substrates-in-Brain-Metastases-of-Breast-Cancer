# =============================================================================
# 10_scRNA_00_check.R —— 单细胞输入文件核对（只读，不改数据）
# 用途：确认注释与 count 矩阵的细胞 ID 完全一致、行/列维度和读取耗时。
# 输出：仅控制台日志，无文件写出。
# =============================================================================
suppressPackageStartupMessages(library(data.table))
# Resolve the shared configuration after relocation; no author-machine paths.
.root <- Sys.getenv("BCMC_PROJECT_ROOT", unset = getwd())
.sources <- c(file.path(.root, "scripts", "00_common.R"),
              file.path(.root, "code", "legacy", "00_common.R"),
              file.path(.root, "code", "legacy", "scripts", "00_common.R"))
.args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(.args)) .sources <- c(file.path(dirname(normalizePath(sub("^--file=", "", .args[1]))), "00_common.R"), .sources)
.sources <- .sources[file.exists(.sources)]
if (!length(.sources)) stop("Cannot find 00_common.R; set BCMC_PROJECT_ROOT or run from project root")
source(.sources[1], encoding = "UTF-8")

checks <- list(
  SMC = list(
    ann = file.path(PROJ, "data/single_cell/coad/raw/GSE132465/GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz"),
    mat = file.path(PROJ, "data/single_cell/coad/raw/GSE132465/GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz")
  ),
  KUL = list(
    ann = file.path(PROJ, "data/single_cell/coad/raw/GSE144735/GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz"),
    mat = file.path(PROJ, "data/single_cell/coad/raw/GSE144735/GSE144735_processed_KUL3_CRC_10X_raw_UMI_count_matrix.txt.gz")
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
