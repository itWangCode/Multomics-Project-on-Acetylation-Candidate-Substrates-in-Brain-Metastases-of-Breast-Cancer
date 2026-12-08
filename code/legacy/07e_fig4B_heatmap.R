# =============================================================================
# 07e_fig4B_heatmap.R —— Fig 4B：101 类模型组合的 C-index 热图（按知识库版式）
# 用途：行 = 模型组合按三队列平均 C-index 降序（失败组合保留为 NA 行），
#       列 = TCGA-COAD / GSE29621 / GSE17536 / 均值；固定色标 0.4–0.8，
#       每格三位小数，顶部彩色列头，右上角放大前 5 名。
# 输入：results/04_AIScore/cindex_all_models.csv、logs/07b_models.log（失败模型名）
# 输出：results/04_AIScore/fig4B_cindex.pdf/png、cindex_all_with_failures.csv
# 依赖包：ComplexHeatmap、circlize、scales、grid
# 版式依据：知识库 wiki/topics/机器学习预后模型.md「组合 C-index 热图：版式要素」
# =============================================================================

stop("Legacy external-average model ranking is disabled; see audited nested COAD validation metrics.")
source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({
  library(ComplexHeatmap); library(circlize); library(scales); library(grid)
})

OUT <- file.path(RES, "04_AIScore")
ci <- fread(file.path(OUT, "cindex_all_models.csv"))

# ---- 一、把失败组合补成 NA 行（不删除，读者能区分“没跑”与“跑了但差”）----
log <- readLines(file.path(PROJ, "logs", "07b_models.log"), warn = FALSE)
fail <- sub("^FAIL\\s+([^:]+):.*$", "\\1", grep("^FAIL", log, value = TRUE))
fail <- unique(fail)
if (length(fail)) {
  ci <- rbind(ci, data.table(model = setdiff(fail, ci$model),
                             TCGA = NA_real_, GSE29621 = NA_real_,
                             GSE17536 = NA_real_, mean_c = NA_real_), fill = TRUE)
}
ci[, mean_c := rowMeans(.SD, na.rm = TRUE), .SDcols = c("TCGA","GSE29621","GSE17536")]
n_all <- nrow(ci); n_eval <- sum(!is.na(ci$mean_c))
setorder(ci, -mean_c, na.last = TRUE)
fwrite(ci, file.path(OUT, "cindex_all_with_failures.csv"))
cat("attempted:", n_all, " evaluable:", n_eval, "
")
# 本机 Mime1 对多数两两组合（尤其 M1==M2、以 Lasso 为一阶段）不产出风险分；
# 按原文「Top 30」展示可评估的前 30 个，完整含 NA 的表写 CSV。
ci <- ci[!is.na(mean_c)][1:min(30, n_eval)]

# ---- 二、主热图（按原文 p007 面板 B 的版式）----
# 原图布局：左侧 3 列队列热图（橙 → 白 → 青，1 → 0.4，黑格线），
# 右侧是**独立的 Mean 水平条形图**（蓝色条 + 底部 0–0.8 刻度 + 条内数值），
# 图例在右：Cohort 色块 + C-index 连续色标。
mat <- as.matrix(ci[, .(TCGA, GSE29621, GSE17536)])
colnames(mat) <- c("TCGA-COAD", "GSE29621", "GSE17536")
rownames(mat) <- ci$model
mean_c <- ci$mean_c

COHORT_COL <- c("TCGA-COAD" = "#A8D5E8", "GSE29621" = "#2C6E9B", "GSE17536" = "#A8D08D")
col_fun <- colorRamp2(c(0.4, 0.62, 1.0), c("#1B9E9E", "#FFFFFF", "#F2A03D"))

ht <- Heatmap(
  mat, col = col_fun, na_col = "grey90",
  cluster_rows = FALSE, cluster_columns = FALSE,
  row_order = seq_len(nrow(mat)), row_names_side = "left",
  row_names_gp = gpar(fontsize = 4.6),
  column_names_side = "top", column_names_rot = 0,
  column_names_gp = gpar(fontsize = 6.5),
  top_annotation = HeatmapAnnotation(
    Cohort = factor(colnames(mat), levels = colnames(mat)),
    col = list(Cohort = COHORT_COL),
    show_annotation_name = FALSE, show_legend = FALSE),
  show_heatmap_legend = FALSE,
  rect_gp = gpar(col = "black", lwd = 0.5),
  width = unit(6.2, "cm"), height = unit(10.5, "cm"),
  cell_fun = function(j, i, x, y, w, h, fill) {
    grid.text(if (is.na(mat[i, j])) "NA" else sprintf("%.3f", mat[i, j]), x, y,
              gp = gpar(fontsize = 3.9))
  })

# 右侧 Mean 条形图 + 条内数值（原图数值压在条上）
ann_bar <- rowAnnotation(
  Mean = anno_barplot(mean_c, ylim = c(0, 0.8), baseline = 0,
                      gp = gpar(fill = "#3E7FA8", col = NA),
                      axis = TRUE,
                      axis_param = list(side = "bottom", labels_rot = 0,
                                        gp = gpar(fontsize = 4.5))),
  width = unit(3.8, "cm"), show_annotation_name = FALSE)

ann_val <- rowAnnotation(
  Value = anno_text(sprintf("%.3f", mean_c), gp = gpar(fontsize = 4)),
  width = unit(1.0, "cm"), show_annotation_name = FALSE)

lgd_cohort <- Legend(labels = names(COHORT_COL), title = "Cohort",
                     legend_gp = gpar(fill = unname(COHORT_COL)),
                     title_gp = gpar(fontsize = 8, fontface = "bold"),
                     labels_gp = gpar(fontsize = 7))
lgd_ci <- Legend(col_fun = col_fun, title = "C-index", at = c(0.4, 0.6, 0.8, 1.0),
                 title_gp = gpar(fontsize = 8, fontface = "bold"),
                 labels_gp = gpar(fontsize = 7))

cat("evaluable:", n_eval, " shown:", nrow(ci), "\n")

render <- function(file, ...) {
  if (grepl("[.]png$", file)) png(file, ...) else pdf(file, ...)
  draw(ht + ann_bar + ann_val,
       heatmap_legend_list = list(lgd_cohort, lgd_ci),
       heatmap_legend_side = "right",
       padding = unit(c(4, 4, 4, 4), "mm"))
  dev.off()
}
render(file.path(OUT, "fig4B_cindex.pdf"), width = 8, height = 7)
render(file.path(OUT, "fig4B_cindex.png"), width = 2400, height = 2100, res = 300)
cat("Fig4B rebuilt\n")
