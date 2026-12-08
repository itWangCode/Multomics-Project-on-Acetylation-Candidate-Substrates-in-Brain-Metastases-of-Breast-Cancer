# =============================================================================
# 11_scRNA_05_panels.R —— 从已保存的 CellChat 对象重绘 Fig 5H / 5K / 5M / 5N / 5P
# 用途：主脚本产出的 fig5K、fig5N 为空图（netAnalysis_signalingRole_heatmap
#       在单通路模式下未画出内容），且 fig5H 的 log2FC 因分母接近 0 被拉到
#       20 以上、压缩了 MK/SPP1 区间；本脚本用同一 CellChat 对象重绘：
#       - fig5H：log2FC 截断到 ±5（原值另存 CSV），点大小 = 通信概率
#       - fig5K / fig5N：MK / SPP1 通路互作概率矩阵热图 + 出/入 centrality 热图
#       - fig5M / fig5P：缩小顶点标签，重绘 circle plot
# 输入：results/05_scRNA/fig5G_cellchat_object.rds
# 输出：覆盖 fig5H_lr_bubble、fig5K_MK_heatmap、fig5M_MDK_NCL_network、
#       fig5N_SPP1_heatmap、fig5P_SPP1_CD44_network（pdf+png）
#       fig5K_MK_centrality.csv、fig5N_SPP1_centrality.csv
#       logs/11_scRNA_05_panels.log
# =============================================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(data.table)
  library(ggplot2)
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
LOG <- file.path(LOGS, "11_scRNA_05_panels.log")
sink(LOG, split = TRUE)
on.exit(sink(), add = TRUE)
logmsg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "-", ..., "\n")

logmsg("START 11_scRNA_05_panels.R")
cc <- readRDS(file.path(SC_RES, "fig5G_cellchat_object.rds"))
grp <- levels(cc@idents)

# ---- Fig 5H：差异 L-R（log2FC 截断 ±5，点大小 = 通信概率）----
prob <- cc@net$prob
pval <- cc@net$pval
lr <- dimnames(prob)[[3]]
getv <- function(a, s, t) as.numeric(a[s, t, ])
dfh <- data.frame(
  interaction_name = lr,
  prob_H = getv(prob, "Epi_AIScoreH", "Myeloid"),
  prob_L = getv(prob, "Epi_AIScoreL", "Myeloid"),
  pval_H = getv(pval, "Epi_AIScoreH", "Myeloid"),
  pval_L = getv(pval, "Epi_AIScoreL", "Myeloid"),
  stringsAsFactors = FALSE
)
db <- CellChatDB.human$interaction
dfh$pathway <- db$pathway_name[match(dfh$interaction_name, db$interaction_name)]
dfh$log2FC_H_vs_L <- log2((dfh$prob_H + 1e-9) / (dfh$prob_L + 1e-9))
dfh$sig <- (dfh$pval_H <= 0.05) | (dfh$pval_L <= 0.05)
dfh$max_prob <- pmax(dfh$prob_H, dfh$prob_L)

sel <- dfh$sig & (dfh$pathway %in% c("MK", "SPP1"))
top_diff <- dfh[dfh$sig, ]
top_diff <- head(top_diff[order(-abs(top_diff$log2FC_H_vs_L)), ], 20)
sel <- dfh$interaction_name %in% unique(c(dfh$interaction_name[sel],
                                          top_diff$interaction_name))
if (!any(sel)) sel <- dfh$sig
if (!any(sel)) sel <- dfh$prob_H > 0 | dfh$prob_L > 0
dfp <- dfh[sel, ]
dfp$pathway_grp <- ifelse(dfp$pathway %in% c("MK", "SPP1"), dfp$pathway, "Other")
dfp <- dfp[order(dfp$pathway_grp, dfp$log2FC_H_vs_L), ]
dfp$label <- paste0(dfp$interaction_name, " (", dfp$pathway, ")")
dfp$label <- factor(dfp$label, levels = dfp$label)
dfp$log2FC_capped <- pmax(pmin(dfp$log2FC_H_vs_L, 5), -5)
fwrite(dfh, file.path(SC_RES, "fig5H_lr_differential.csv"))
fwrite(dfp, file.path(SC_RES, "fig5H_lr_bubble_data.csv"))
logmsg("fig5H: ", nrow(dfp), " pairs; log2FC range ",
       round(min(dfp$log2FC_H_vs_L), 2), " to ",
       round(max(dfp$log2FC_H_vs_L), 2))

pH <- ggplot(dfp, aes(x = log2FC_capped, y = label)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey55") +
  geom_point(aes(size = max_prob, colour = pathway_grp)) +
  scale_size_area(max_size = 7, name = "Communication\nprobability") +
  scale_colour_manual(values = c(MK = "#C51B7D", SPP1 = "#2166AC",
                                 Other = "grey60"), name = "Pathway") +
  labs(title = "Descriptive L-R probability ratios: substrate-module H/L to Myeloid",
       subtitle = sprintf("%d L-R pairs with p <= 0.05; x-axis capped at +/-5 (raw max %.1f)",
                          nrow(dfp), max(abs(dfp$log2FC_H_vs_L))),
       x = "log2 fold-change (H / L), capped at +/-5", y = NULL) +
  theme_pub(8) +
  theme(axis.text.y = element_text(size = 6.5),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.2))
ggsave(file.path(SC_RES, "fig5H_lr_bubble.pdf"), pH, width = 6.8, height = 6.2,
       device = cairo_pdf)
ggsave(file.path(SC_RES, "fig5H_lr_bubble.png"), pH, width = 6.8, height = 6.2,
       dpi = 300)
logmsg("fig5H redrawn")

# ---- Fig 5K / 5N：通路概率矩阵 + centrality ----
draw_pathway <- function(cc, pw, fname) {
  mat <- cc@netP$prob[, , pw, drop = FALSE][, , 1]
  mat <- mat[grp, grp, drop = FALSE]
  cent <- cc@netP$centr[[pw]]
  if (is.null(cent)) stop("centrality missing for ", pw)
  cm <- rbind(outgoing = cent$outdeg[grp], incoming = cent$indeg[grp])
  info <- cent$info[grp]
  if (all(is.na(info))) info <- as.numeric(cent$info)
  fwrite(data.frame(cell_group = grp, outgoing = cent$outdeg[grp],
                    incoming = cent$indeg[grp],
                    information_flow = info),
         file.path(SC_RES, paste0(fname, "_centrality.csv")))
  lim1 <- c(0, max(mat, na.rm = TRUE)); if (lim1[2] <= 0) lim1[2] <- 1
  ht1 <- Heatmap(mat, name = paste0(pw, " prob"),
                 col = colorRamp2(lim1, c("white", "#B2182B")),
                 cluster_rows = FALSE, cluster_columns = FALSE,
                 row_names_side = "left", column_names_rot = 45,
                 row_names_gp = gpar(fontsize = 8),
                 column_names_gp = gpar(fontsize = 8),
                 column_title = paste0(pw, " signaling (communication probability)"),
                 column_title_gp = gpar(fontsize = 10, fontface = "bold"),
                 cell_fun = function(j, i, x, y, w, h, fill) {
                   v <- mat[i, j]
                   if (!is.na(v) && v > 0)
                     grid.text(formatC(v, format = "f", digits = 2), x, y,
                               gp = gpar(fontsize = 6.5))
                 },
                 heatmap_legend_param = list(title_gp = gpar(fontsize = 8),
                                             labels_gp = gpar(fontsize = 7)))
  lim2 <- c(0, max(cm, na.rm = TRUE)); if (lim2[2] <= 0) lim2[2] <- 1
  ht2 <- Heatmap(cm, name = "Centrality",
                 col = colorRamp2(lim2, c("white", "#2166AC")),
                 cluster_rows = FALSE, cluster_columns = FALSE,
                 row_names_side = "left", column_names_rot = 45,
                 row_names_gp = gpar(fontsize = 9),
                 column_names_gp = gpar(fontsize = 8),
                 column_title = paste0(pw, " signaling role (outgoing / incoming)"),
                 column_title_gp = gpar(fontsize = 10, fontface = "bold"),
                 cell_fun = function(j, i, x, y, w, h, fill) {
                   v <- cm[i, j]
                   if (!is.na(v) && v > 0)
                     grid.text(formatC(v, format = "f", digits = 2), x, y,
                               gp = gpar(fontsize = 6.5))
                 },
                 heatmap_legend_param = list(title_gp = gpar(fontsize = 8),
                                             labels_gp = gpar(fontsize = 7)))
  cairo_pdf(file.path(SC_RES, paste0(fname, ".pdf")), width = 8.4, height = 8.2)
  draw(ht1 %v% ht2)
  dev.off()
  png(file.path(SC_RES, paste0(fname, ".png")), width = 8.4, height = 8.2,
      units = "in", res = 300)
  draw(ht1 %v% ht2)
  dev.off()
  logmsg(fname, "redrawn")
}
draw_pathway(cc, "MK", "fig5K_MK_heatmap")
draw_pathway(cc, "SPP1", "fig5N_SPP1_heatmap")

# ---- Fig 5M / 5P：circle plot（缩小标签）----
save_circle <- function(pair, signaling, fname, w = 6, h = 5.5) {
  cairo_pdf(file.path(SC_RES, paste0(fname, ".pdf")), width = w, height = h)
  netVisual_individual(cc, signaling = signaling, pairLR.use = pair,
                       layout = "circle", vertex.label.cex = 0.7,
                       vertex.size.max = 6, edge.width.max = 5)
  dev.off()
  png(file.path(SC_RES, paste0(fname, ".png")), width = w, height = h,
      units = "in", res = 300)
  netVisual_individual(cc, signaling = signaling, pairLR.use = pair,
                       layout = "circle", vertex.label.cex = 0.7,
                       vertex.size.max = 6, edge.width.max = 5)
  dev.off()
  logmsg(fname, "redrawn")
}
save_circle("MDK_NCL", "MK", "fig5M_MDK_NCL_network")
save_circle("SPP1_CD44", "SPP1", "fig5P_SPP1_CD44_network")

logmsg("DONE")
