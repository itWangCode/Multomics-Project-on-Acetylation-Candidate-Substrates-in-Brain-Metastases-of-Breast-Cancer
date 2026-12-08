# =============================================================================
# 26_ST_export_commot.R —— 把 4 张 Visium 切片导出成 COMMOT 可读的稀疏矩阵
# 用途：Fig 6J/6K 需要 spot 级表达 + 空间坐标做 MDK-NCL 与 SPP1-CD44 的空间通讯，
#       COMMOT 是 Python 包，Seurat 对象不能直接读，这里导出 MatrixMarket 三件套 + 坐标表。
# 输入：data/processed/st_objects.qs2（4 个 Seurat 对象）、results/06_ST/spot_scores.csv
# 输出：temp/commot/<sample>/{matrix.mtx.gz, genes.tsv, barcodes.tsv, coords.csv}
# 依赖包：qs2、Matrix、Seurat
# 口径：导出 counts 层（COMMOT 内部自行归一化）；坐标取 Seurat 的 spatial 坐标（像素）。
# =============================================================================

source("d:/AAA生信课程/论文复现/016/scripts/00_common.R")
suppressPackageStartupMessages({ library(qs2); library(Seurat); library(Matrix) })

st <- qs_read(file.path(DATA, "processed", "st_objects.qs2"))
sc <- fread(file.path(RES, "06_ST", "spot_scores.csv"))
OUT <- file.path(PROJ, "temp", "commot")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

for (nm in names(st)) {
  obj <- st[[nm]]
  d <- file.path(OUT, nm); dir.create(d, showWarnings = FALSE, recursive = TRUE)
  cnt <- GetAssayData(obj, assay = "Spatial", layer = "counts")
  m <- as(cnt, "dgCMatrix")
  Matrix::writeMM(m, file.path(d, "matrix.mtx"))
  writeLines(rownames(m), file.path(d, "genes.tsv"))
  writeLines(colnames(m), file.path(d, "barcodes.tsv"))
  xy <- GetTissueCoordinates(obj)
  xy <- data.frame(barcode = rownames(xy), x = xy[, 1], y = xy[, 2])
  xy <- merge(xy, sc[sample == nm, .(barcode, Epi_AIScoreH, Macro_SPP1, tumor_stroma)],
              by = "barcode", all.x = TRUE)
  fwrite(xy, file.path(d, "coords.csv"))
  cat(nm, "spots:", ncol(m), "genes:", nrow(m), "coords:", nrow(xy), "\n")
}
cat("export done:", OUT, "\n")
