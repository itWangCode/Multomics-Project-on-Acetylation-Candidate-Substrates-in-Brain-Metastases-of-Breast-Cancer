# =============================================================================
# 10_scRNA_01b_marker_validation.R —— 重算 marker 复核表（log-normalized 均值）
# 用途：AverageExpression(layer="data") 返回的是 expm1 回变换后的值，
#       不适合直接当"平均表达"写表；本脚本直接从 data 层逐类求均值并覆盖
#       results/05_scRNA/fig5B_marker_validation.csv。
# 输入：data/processed/scrna_atlas_precnv.qs2
# 输出：results/05_scRNA/fig5B_marker_validation.csv
#       logs/10_scRNA_01b_marker_validation.log
# =============================================================================
suppressPackageStartupMessages({
  library(Seurat); library(qs2); library(Matrix); library(data.table)
})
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
SC_RES <- file.path(RES, "05_scRNA")
LOG <- file.path(LOGS, "10_scRNA_01b_marker_validation.log")
sink(LOG, split = TRUE)
on.exit(sink(), add = TRUE)
cat(format(Sys.time(), "%H:%M:%S"), "- START 10_scRNA_01b_marker_validation.R\n")

obj <- qs_read(file.path(DATA, "processed/scrna_atlas_precnv.qs2"), nthreads = 8)
ct_levels <- c("T/NK", "B", "Plasma", "Myeloid", "Mast",
               "Fibroblast", "Endothelial", "Epithelial", "Glial")
markers <- list(
  "T/NK" = c("CD3D", "CD3E"), "B" = c("MS4A1", "CD79A"),
  "Plasma" = c("MZB1", "JCHAIN"), "Myeloid" = c("LYZ", "CD68", "CD14"),
  "Mast" = c("TPSAB1", "CPA3"), "Fibroblast" = c("COL1A1", "DCN"),
  "Endothelial" = c("PECAM1", "VWF"), "Epithelial" = c("EPCAM", "KRT18"),
  "Glial" = c("PLP1", "S100B")
)
dat <- GetAssayData(obj, assay = "RNA", layer = "data")
genes <- unlist(markers)
mean_log <- sapply(ct_levels, function(g) {
  Matrix::rowMeans(dat[genes, obj$celltype == g, drop = FALSE])
})
val <- do.call(rbind, lapply(names(markers), function(ct) {
  do.call(rbind, lapply(markers[[ct]], function(g) {
    v <- mean_log[g, ]
    data.frame(marker = g, expected = ct,
               top_celltype = names(v)[which.max(v)],
               expected_mean_log = unname(v[[ct]]),
               top_mean_log = unname(max(v)),
               pass = names(v)[which.max(v)] == ct)
  }))
}))
fwrite(val, file.path(SC_RES, "fig5B_marker_validation.csv"))
cat("markers pass:", sum(val$pass), "/", nrow(val), "\n")
cat("range of mean log-normalized expression:", round(range(val$expected_mean_log), 2), "\n")
cat("DONE\n")
