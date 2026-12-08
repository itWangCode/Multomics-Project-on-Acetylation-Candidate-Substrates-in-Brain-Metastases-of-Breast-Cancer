# =============================================================================
# 11_scRNA_03_cellchat.R —— Fig 5G-5P：10 类细胞 CellChat 通讯分析
# 用途：把 atlas 的 9 大类重构成 10 类（上皮拆成 Epi_AIScoreH / Epi_AIScoreL），
#       用 CellChatDB.human 在合并对象上做细胞通讯分析（C++ 加速版 computeCommunProb_fast），输出互作热图、
#       恶性两类 vs 髓系的差异 L-R 点图、MK / SPP1 通路的 centrality、L-R 贡献
#       与 MDK-NCL / SPP1-CD44 网络图。
# 输入：data/processed/scrna_atlas.qs2
#       data/processed/scrna_malignant.qs2（Epi_AIScoreH/L 标签）
# 输出：results/05_scRNA/fig5G_interaction_heatmap.{pdf,png}
#       results/05_scRNA/fig5H_lr_bubble.{pdf,png}
#       results/05_scRNA/fig5K_MK_heatmap.{pdf,png}
#       results/05_scRNA/fig5L_MK_contribution.{pdf,png}
#       results/05_scRNA/fig5M_MDK_NCL_network.{pdf,png}
#       results/05_scRNA/fig5N_SPP1_heatmap.{pdf,png}
#       results/05_scRNA/fig5O_SPP1_contribution.{pdf,png}
#       results/05_scRNA/fig5P_SPP1_CD44_network.{pdf,png}
#       results/05_scRNA/fig5G_*.csv / fig5H_*.csv / fig5K_*.csv /
#       results/05_scRNA/fig5L_*.csv / fig5N_*.csv / fig5O_*.csv
#       results/05_scRNA/fig5G_P_cellchat_status.csv
#       logs/11_scRNA_03_cellchat.log
# 口径：CellChatDB.human，整体合并对象一次跑（未按 29 个样本分层）。
#       filterCommunication(min.cells=10)；identifyOverExpressedGenes 默认。
#       computeCommunProb：默认 nboot=100 在 45,698 细胞上实测约 20 min 仅到
#       2%（单次置换需在 4.6 万细胞上重算组均值），无法在可接受时间内完成；
#       因此改用知识库 009 项目的等价 C++ 快版 computeCommunProb_fast
#       （scripts/cellchat_fast_prob.R，分组截尾均值与 aggregate() 对拍最大差
#       1.1e-16），nboot = 20。该快版只支持 type = "truncatedMean" (trim=0.1)，
#       与 CellChat 默认 triMean（mean(Q1, median, median, Q3)）估计量不同，
#       这是本图组唯一的方法口径偏离，已在交付说明中列明。
#       注：CNV 分数 <= 中位的上皮细胞不进入恶性两类，也不进入本 CellChat 的
#       10 类（共 45,698 个细胞）；这一点在 fig5G_P_cellchat_status.csv 中记录。
# =============================================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
  library(qs2)
  library(Matrix)
  library(data.table)
  library(ggplot2)
  library(ComplexHeatmap)
  library(circlize)
  library(future)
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

LOG <- file.path(LOGS, "11_scRNA_03_cellchat.log")
sink(LOG, split = TRUE)
on.exit(sink(), add = TRUE)
logmsg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "-", ..., "\n")
t_start <- Sys.time()

logmsg("START 11_scRNA_03_cellchat.R")
set.seed(1)
status <- data.frame(step = character(), ok = logical(), detail = character(),
                     stringsAsFactors = FALSE)
set_status <- function(step, ok, detail = "") {
  status[nrow(status) + 1, ] <<- list(step, ok, detail)
  logmsg("[", ifelse(ok, "OK", "FAIL"), "] ", step, " - ", detail)
}

save_base_plot <- function(expr, name, w = 6, h = 6) {
  pdf_p <- file.path(SC_RES, paste0(name, ".pdf"))
  png_p <- file.path(SC_RES, paste0(name, ".png"))
  cairo_pdf(pdf_p, width = w, height = h); eval.parent(substitute(expr)); dev.off()
  png(png_p, width = w, height = h, units = "in", res = 300)
  eval.parent(substitute(expr)); dev.off()
  invisible(c(pdf_p, png_p))
}

# ---- 一、构建 10 类标签 ----
atlas <- qs_read(file.path(PROC, "scrna_atlas.qs2"), nthreads = 8)
mal <- qs_read(file.path(PROC, "scrna_malignant.qs2"), nthreads = 8)
md <- atlas$seurat@meta.data
ct10 <- setNames(as.character(md$celltype), rownames(md))
ct10[ct10 == "Epithelial"] <- NA_character_
lab <- as.character(mal$seurat$cellstate)
names(lab) <- colnames(mal$seurat)
ct10[names(lab)] <- lab
ct10[ct10 == "T/NK"] <- "T_NK"
keep <- !is.na(ct10)
cells_keep <- names(ct10)[keep]
logmsg("cells retained for CellChat:", sum(keep), "/", length(ct10),
       "; excluded CNV-low epithelial:", sum(is.na(ct10)))

grp_levels <- c("Epi_AIScoreH", "Epi_AIScoreL", "T_NK", "B", "Plasma",
                "Myeloid", "Mast", "Fibroblast", "Endothelial", "Glial")
ct10f <- factor(ct10[keep], levels = grp_levels)
names(ct10f) <- cells_keep
stopifnot(!anyNA(ct10f))
print(table(ct10f))

obj <- subset(atlas$seurat, cells = cells_keep)
rm(atlas); gc(verbose = FALSE)
data.input <- LayerData(obj, assay = "RNA", layer = "data")
meta <- data.frame(labels = ct10f, row.names = cells_keep)
logmsg("data.input:", nrow(data.input), "genes x", ncol(data.input), "cells")

# ---- 二、CellChat 对象与标准流程 ----
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels")
cellchat@DB <- CellChatDB.human
cellchat <- subsetData(cellchat)
logmsg("subsetData done; signaling genes:", nrow(cellchat@data.signaling))

plan(multisession, workers = 4)
options(future.globals.maxSize = 12 * 1024^3)

t0 <- Sys.time()
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
set_status("identifyOverExpressedGenes/Interactions", TRUE,
           paste0(round(difftime(Sys.time(), t0, units = "mins"), 1), " min"))

t0 <- Sys.time()
# 用知识库 009 项目的 C++ 等价实现（分组截尾均值改由 C++ 计算，算法其余部分逐行一致）：
# 5 万细胞上原版 computeCommunProb 小时级，快版约 4 分钟。
# 注意：该实现只支持 type = "truncatedMean"（trim=0.1），与 triMean 估计量不同，已记入偏离表。
# 快版是单进程 OpenMP 实现；先关掉前面的 multisession，否则 future worker 会
# 各自持有一份大对象，在多线程之外再叠加内存占用
plan(sequential)
nboot <- as.integer(Sys.getenv("CELLCHAT_NBOOT", "1000"))
if (nboot < 100) stop("CELLCHAT_NBOOT must be >=100 (1000 recommended)")
if (Sys.getenv("CELLCHAT_ENGINE", "official") == "fast") {
  warning("Custom CellChat accelerator: audit dependency version; truncatedMean differs from official triMean default")
  Rcpp::sourceCpp(file.path(dirname(.sources[1]), "cellchat_trimmean.cpp"))
  source(file.path(dirname(.sources[1]), "cellchat_fast_prob.R"))
  cellchat <- computeCommunProb_fast(cellchat, type = "truncatedMean", trim = 0.1,
                                   nboot = nboot, seed.use = 1, nthreads = 8)
} else {
  cellchat <- computeCommunProb(cellchat, type = "triMean", nboot = nboot, seed.use = 1)
}
warning("Pooled CellChat is descriptive. Its connection permutation P values do not test between-patient differential communication.")

set_status("computeCommunProb", TRUE,
           paste0("nboot=", nboot, "; ",
                  round(difftime(Sys.time(), t0, units = "mins"), 1), " min"))

cellchat <- filterCommunication(cellchat, min.cells = 10)
t0 <- Sys.time()
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
set_status("computeCommunProbPathway/aggregateNet/centrality", TRUE,
           paste0(round(difftime(Sys.time(), t0, units = "mins"), 1), " min"))
plan(sequential)

saveRDS(cellchat, file.path(SC_RES, "fig5G_cellchat_object.rds"))
logmsg("cellchat object saved")

# ---- 三、Fig 5G：10 类互作强度/数量热图 ----
w <- cellchat@net$weight
cnt <- cellchat@net$count
fwrite(as.data.frame(as.table(w)), file.path(SC_RES, "fig5G_interaction_matrix_weight.csv"))
fwrite(as.data.frame(as.table(cnt)), file.path(SC_RES, "fig5G_interaction_matrix_count.csv"))

draw_heat <- function(m, title, fname, digits = 1) {
  lim <- c(0, max(m, na.rm = TRUE))
  cf <- colorRamp2(lim, c("white", "#B2182B"))
  ht <- Heatmap(m, name = title, col = cf,
                cluster_rows = FALSE, cluster_columns = FALSE,
                row_names_side = "left", column_names_rot = 45,
                row_names_gp = gpar(fontsize = 9),
                column_names_gp = gpar(fontsize = 9),
                column_title = title,
                column_title_gp = gpar(fontsize = 10, fontface = "bold"),
                cell_fun = function(j, i, x, y, width, height, fill) {
                  v <- m[i, j]
                  if (!is.na(v) && v > 0)
                    grid.text(formatC(v, format = "f", digits = digits),
                              x, y, gp = gpar(fontsize = 6.5))
                },
                heatmap_legend_param = list(title_gp = gpar(fontsize = 8),
                                            labels_gp = gpar(fontsize = 7)))
  cairo_pdf(file.path(SC_RES, paste0(fname, ".pdf")), width = 7.6, height = 6.4)
  draw(ht); dev.off()
  png(file.path(SC_RES, paste0(fname, ".png")), width = 7.6, height = 6.4,
      units = "in", res = 300)
  draw(ht); dev.off()
}
draw_heat(w, "Interaction strength", "fig5G_interaction_heatmap", digits = 1)
set_status("fig5G_interaction_heatmap", TRUE,
           paste0(nrow(w), " x ", ncol(w), " groups"))

# ---- 四、Fig 5H：恶性两类 -> 髓系 的差异 L-R ----
prob <- cellchat@net$prob       # dim: source x target x L-R
pval <- cellchat@net$pval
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
# nboot = 20 时 CellChat 的 p 值为 nReject/nboot（最小非零值 0.05），
# 因此显著性判据用 <= 0.05（等价于观测值大于全部 20 次置换）
dfh$sig <- (dfh$pval_H <= 0.05) | (dfh$pval_L <= 0.05)
dfh$neglog10p <- -log10(pmax(pmin(dfh$pval_H, dfh$pval_L), 1e-4))

sel <- dfh$sig & (dfh$pathway %in% c("MK", "SPP1"))
top_diff <- dfh[dfh$sig, ]
top_diff <- head(top_diff[order(-abs(top_diff$log2FC_H_vs_L)), ], 20)
sel <- dfh$interaction_name %in% unique(c(dfh$interaction_name[sel],
                                          top_diff$interaction_name))
if (!any(sel)) {
  sel <- dfh$sig
  logmsg("no MK/SPP1 significant pairs; plotting all significant L-R")
}
if (!any(sel)) {
  sel <- dfh$prob_H > 0 | dfh$prob_L > 0
  logmsg("no significant L-R at all; plotting all with non-zero probability")
}
dfp <- dfh[sel, ]
dfp$pathway_grp <- ifelse(dfp$pathway %in% c("MK", "SPP1"), dfp$pathway, "Other")
dfp <- dfp[order(dfp$pathway_grp, dfp$log2FC_H_vs_L), ]
dfp$label <- paste0(dfp$interaction_name, " (", dfp$pathway, ")")
dfp$label <- factor(dfp$label, levels = dfp$label)
fwrite(dfh, file.path(SC_RES, "fig5H_lr_differential.csv"))
fwrite(dfp, file.path(SC_RES, "fig5H_lr_bubble_data.csv"))

pH <- ggplot(dfp, aes(x = log2FC_H_vs_L, y = label)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey55") +
  geom_point(aes(size = neglog10p, colour = pathway_grp)) +
  scale_size_area(max_size = 6, name = "-log10 connection P") +
  scale_colour_manual(values = c(MK = "#C51B7D", SPP1 = "#2166AC",
                                 Other = "grey60"), name = "Pathway") +
  labs(title = "Descriptive L-R probability ratios: substrate-module H/L to Myeloid",
       subtitle = sprintf("%d L-R pairs; MK/SPP1 forced in when significant",
                          nrow(dfp)),
       x = "log2 fold-change (H / L)", y = NULL) +
  theme_pub(8) +
  theme(axis.text.y = element_text(size = 6.5),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.2))
ggsave(file.path(SC_RES, "fig5H_lr_bubble.pdf"), pH, width = 6.8, height = 6.2,
       device = cairo_pdf)
ggsave(file.path(SC_RES, "fig5H_lr_bubble.png"), pH, width = 6.8, height = 6.2,
       dpi = 300)
set_status("fig5H_lr_bubble", TRUE, paste0(nrow(dfp), " L-R pairs shown"))

# ---- 五、通路级矩阵与图 ----
pathway_matrix <- function(cc, pw) {
  # netP$prob: source x target x pathway（computeCommunProbPathway 的产物）
  a <- cc@netP$prob
  if (length(dim(a)) != 3) stop("netP$prob is not 3-dimensional")
  if (!(pw %in% dimnames(a)[[3]])) stop("pathway not found: ", pw)
  a[, , pw, drop = FALSE][, , 1]
}

centrality_heat <- function(cc, pw, fname) {
  pdf_p <- file.path(SC_RES, paste0(fname, ".pdf"))
  png_p <- file.path(SC_RES, paste0(fname, ".png"))
  cairo_pdf(pdf_p, width = 11, height = 5)
  netAnalysis_signalingRole_heatmap(cc, signaling = pw, pattern = "all",
                                    font.size = 7, font.size.title = 9,
                                    width = 8, height = 4)
  dev.off()
  png(png_p, width = 11, height = 5, units = "in", res = 300)
  netAnalysis_signalingRole_heatmap(cc, signaling = pw, pattern = "all",
                                    font.size = 7, font.size.title = 9,
                                    width = 8, height = 4)
  dev.off()
  invisible(c(pdf_p, png_p))
}

contribution <- function(cc, pw, fname) {
  p <- netAnalysis_contribution(cc, signaling = pw)
  ggsave(file.path(SC_RES, paste0(fname, ".pdf")), p, width = 6.2, height = 3.6,
         device = cairo_pdf)
  ggsave(file.path(SC_RES, paste0(fname, ".png")), p, width = 6.2, height = 3.6,
         dpi = 300)
  d <- netAnalysis_contribution(cc, signaling = pw, return.data = TRUE)
  fwrite(d$LR.contribution, file.path(SC_RES, paste0(fname, ".csv")))
  invisible(p)
}

# MK
mk_ok <- tryCatch({
  mm <- pathway_matrix(cellchat, "MK")
  fwrite(as.data.frame(as.table(mm)), file.path(SC_RES, "fig5K_MK_prob_matrix.csv"))
  centrality_heat(cellchat, "MK", "fig5K_MK_heatmap")
  contribution(cellchat, "MK", "fig5L_MK_contribution")
  set_status("fig5K/fig5L (MK)", TRUE, "")
  TRUE
}, error = function(e) {
  set_status("fig5K/fig5L (MK)", FALSE, conditionMessage(e)); FALSE
})

mk_net_ok <- tryCatch({
  save_base_plot(netVisual_individual(cellchat, signaling = "MK",
                                      pairLR.use = "MDK_NCL",
                                      layout = "circle"),
                 "fig5M_MDK_NCL_network", w = 6, h = 5.5)
  set_status("fig5M_MDK_NCL_network", TRUE, "")
  TRUE
}, error = function(e) {
  set_status("fig5M_MDK_NCL_network", FALSE, conditionMessage(e)); FALSE
})

# SPP1
spp1_ok <- tryCatch({
  sm <- pathway_matrix(cellchat, "SPP1")
  fwrite(as.data.frame(as.table(sm)), file.path(SC_RES, "fig5N_SPP1_prob_matrix.csv"))
  centrality_heat(cellchat, "SPP1", "fig5N_SPP1_heatmap")
  contribution(cellchat, "SPP1", "fig5O_SPP1_contribution")
  set_status("fig5N/fig5O (SPP1)", TRUE, "")
  TRUE
}, error = function(e) {
  set_status("fig5N/fig5O (SPP1)", FALSE, conditionMessage(e)); FALSE
})

spp1_net_ok <- tryCatch({
  save_base_plot(netVisual_individual(cellchat, signaling = "SPP1",
                                      pairLR.use = "SPP1_CD44",
                                      layout = "circle"),
                 "fig5P_SPP1_CD44_network", w = 6, h = 5.5)
  set_status("fig5P_SPP1_CD44_network", TRUE, "")
  TRUE
}, error = function(e) {
  set_status("fig5P_SPP1_CD44_network", FALSE, conditionMessage(e)); FALSE
})

# ---- 六、状态表 ----
status <- rbind(status, data.frame(
  step = "cellchat_run", ok = TRUE,
  detail = sprintf("cells=%d; groups=%d; pathways=%d; runtime=%.1f min",
                   ncol(cellchat@data.signaling), length(levels(ct10f)),
                   length(cellchat@netP$pathways),
                   as.numeric(difftime(Sys.time(), t_start, units = "mins")))))
fwrite(status, file.path(SC_RES, "fig5G_P_cellchat_status.csv"))
print(status)

logmsg("DONE; elapsed",
       round(difftime(Sys.time(), t_start, units = "mins"), 1), "min")
