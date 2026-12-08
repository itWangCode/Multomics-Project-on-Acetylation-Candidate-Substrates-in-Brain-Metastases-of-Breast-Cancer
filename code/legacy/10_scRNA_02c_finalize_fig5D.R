# =============================================================================
# 10_scRNA_02c_finalize_fig5D.R —— Fig 5D 热图 + 最终 atlas 落盘
# 用途：读取 02a/02b 产出的 scrna_cnv_result.rds，画上皮细胞 CNV 热图，
#       写逐细胞 CNV 分数 CSV，并把 CNV score 合并进最终 scrna_atlas.qs2。
# 输入：data/processed/scrna_atlas_precnv.qs2
#       data/processed/scrna_cnv_result.rds（infercnv 或 fastCNV 分支）
# 输出：results/05_scRNA/fig5D_infercnv.{pdf,png}
#       results/05_scRNA/fig5D_cnv_scores.csv
#       results/05_scRNA/fig5D_cnv_summary.csv
#       results/05_scRNA/fig5D_cells_samples.csv
#       data/processed/scrna_atlas.qs2（list: seurat/meta/cnv_method）
#       logs/10_scRNA_02c_finalize_fig5D.log
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
  library(Matrix)
  library(data.table)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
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
PROC   <- file.path(DATA, "processed")
dir.create(SC_RES, showWarnings = FALSE, recursive = TRUE)

LOG <- file.path(LOGS, "10_scRNA_02c_finalize_fig5D.log")
sink(LOG, split = TRUE)
on.exit(sink(), add = TRUE)
logmsg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "-", ..., "\n")

logmsg("START 10_scRNA_02c_finalize_fig5D.R")
res <- readRDS(file.path(PROC, "scrna_cnv_result.rds"))
logmsg("CNV method:", res$method, "; matrix:", nrow(res$mat), "x", ncol(res$mat),
       "; epithelial:", nrow(res$meta))

# ---- 一、逐细胞 CNV 分数 CSV ----
scores <- res$meta
scores$method <- res$method
fwrite(scores, file.path(SC_RES, "fig5D_cnv_scores.csv"))

summ <- data.frame(
  method = res$method,
  n_epithelial = nrow(scores),
  n_samples = length(unique(scores$sample)),
  n_patients = length(unique(scores$patient)),
  n_reference = res$params$n_reference,
  reference = res$params$reference,
  median_cnv_score = round(median(scores$cnv_score), 4),
  q1_cnv_score = round(quantile(scores$cnv_score, 0.25), 4),
  q3_cnv_score = round(quantile(scores$cnv_score, 0.75), 4),
  runtime_min = round(res$params$runtime_min, 1)
)
fwrite(summ, file.path(SC_RES, "fig5D_cnv_summary.csv"))
print(summ)

fwrite(data.frame(figure = "fig5D_infercnv",
                  n_cells = nrow(scores),
                  n_samples = length(unique(scores$sample)),
                  method = res$method,
                  note = "tumor epithelial cells; reference = 500 B/T cells"),
       file.path(SC_RES, "fig5D_cells_samples.csv"))

# ---- 二、Fig 5D 热图 ----
mat <- res$mat
meta <- res$meta
center <- if (res$method == "infercnv") 1 else 0
mat_plot <- mat - center

lim <- as.numeric(quantile(abs(mat_plot), 0.995, na.rm = TRUE))
if (!is.finite(lim) || lim <= 0) lim <- max(abs(mat_plot), na.rm = TRUE)
col_fun <- colorRamp2(c(-lim, 0, lim), c("#2166AC", "white", "#B2182B"))

chr <- res$chr
split_rows <- length(unique(chr)) > 1 && all(grepl("^chr", chr))
row_split <- if (split_rows) factor(chr, levels = unique(chr)) else NULL

ha <- HeatmapAnnotation(
  Cohort = factor(meta$cohort, levels = c("SMC", "KUL")),
  col = list(Cohort = c(SMC = "#3B6FB6", KUL = "#E08A1E")),
  simple_anno_size = unit(3, "mm"),
  annotation_name_gp = gpar(fontsize = 8),
  annotation_legend_param = list(title_gp = gpar(fontsize = 8),
                                 labels_gp = gpar(fontsize = 7))
)

ht <- Heatmap(
  mat_plot,
  name = "CNV signal",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = row_split,
  cluster_row_slices = FALSE,
  column_split = factor(meta$cohort, levels = c("SMC", "KUL")),
  cluster_column_slices = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  top_annotation = ha,
  use_raster = TRUE,
  raster_quality = 2,
  row_title_rot = 0,
  row_title_gp = gpar(fontsize = 8),
  row_gap = unit(0.15, "mm"),
  border = TRUE,
  heatmap_legend_param = list(title_gp = gpar(fontsize = 8),
                              labels_gp = gpar(fontsize = 7))
)

ttl <- sprintf("Epithelial cells (n = %s) - reference: B/T cells (%s)",
               format(nrow(meta), big.mark = ","), res$method)

pdf_path <- file.path(SC_RES, "fig5D_infercnv.pdf")
cairo_pdf(pdf_path, width = 12, height = 7)
draw(ht, column_title = ttl,
     column_title_gp = gpar(fontsize = 11, fontface = "bold"))
dev.off()

png_path <- file.path(SC_RES, "fig5D_infercnv.png")
png(png_path, width = 12, height = 7, units = "in", res = 300)
draw(ht, column_title = ttl,
     column_title_gp = gpar(fontsize = 11, fontface = "bold"))
dev.off()
logmsg("fig5D saved:", pdf_path, "and", png_path)

# ---- 三、合并 CNV score，写最终 atlas ----
obj <- qs_read(file.path(PROC, "scrna_atlas_precnv.qs2"), nthreads = 8)
md <- obj@meta.data
md$cnv_score <- NA_real_
idx <- match(scores$cell, rownames(md))
if (anyNA(idx)) stop("CNV score cells not found in atlas")
md$cnv_score[idx] <- scores$cnv_score
obj$cnv_score <- md$cnv_score
n_epi <- sum(md$celltype == "Epithelial")
n_scored <- sum(!is.na(md$cnv_score))
logmsg("epithelial cells:", n_epi, " with CNV score:", n_scored)
if (n_epi != n_scored) warning("not all epithelial cells received a CNV score")

meta_out <- md[, c("cohort", "sample", "patient", "celltype",
                   "celltype_original", "cell_subtype_original",
                   "seurat_clusters", "cnv_score",
                   "nCount_RNA", "nFeature_RNA", "percent.mt")]
atlas <- list(seurat = obj, meta = meta_out,
              cnv_method = res$method, cnv_params = res$params)
qs_save(atlas, file.path(PROC, "scrna_atlas.qs2"), nthreads = 8)
logmsg("saved data/processed/scrna_atlas.qs2")
rm(atlas, obj, md); gc(verbose = FALSE)

# ---- 四、回读校验 ----
chk <- qs_read(file.path(PROC, "scrna_atlas.qs2"), nthreads = 8)
stopifnot(inherits(chk$seurat, "Seurat"))
stopifnot(all(c("counts", "data") %in% Layers(chk$seurat[["RNA"]])))
stopifnot(nrow(chk$meta) == ncol(chk$seurat))
stopifnot(all(c("sample", "patient", "celltype", "cnv_score") %in% names(chk$meta)))
logmsg("RELOAD OK: ", ncol(chk$seurat), "cells; layers:",
       paste(Layers(chk$seurat[["RNA"]]), collapse = ","),
       "; cnv_method:", chk$cnv_method)
logmsg("DONE")
