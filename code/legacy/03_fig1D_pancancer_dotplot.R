# =============================================================================
# 03_fig1D_pancancer_dotplot.R —— Fig 1D：33 个酶在 29 个癌种的表达改变与预后
# 用途：复现 Fig 1D 点图。单元格底色 = 肿瘤 vs 正常的 logFC（红上调/绿下调），
#       圆点 = OS log-rank 显著性与预后方向（紫 favorable / 蓝 unfavorable，
#       点大小 = P 值），左侧条形 = 显著上调/下调癌种数，星号 = 方向比例 >25%。
# 输入：results/01_pancancer/enzyme_pancancer_bind_stats.csv
#       results/01_pancancer/enzyme_pancancer_stats.csv（无 GTEx 匹配时补 CHOL）
# 输出：results/02_fig1/fig1D_pancancer_dotplot.pdf/.png
#       results/02_fig1/fig1D_cell_values.csv（图内每个格子的实际数值）
# 依赖包：ggplot2、data.table、patchwork
# 关键口径：logFC 来自 limma（log2(TPM+1)）；生存按中位二分 + log-rank；
#           星号阈值 25%（原文图注）；点只画 log-rank P<0.05。
# =============================================================================

source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({ library(patchwork) })

outdir <- file.path(RES, "02_fig1")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

b <- fread(file.path(RES, "01_pancancer", "enzyme_pancancer_bind_stats.csv"))
t <- fread(file.path(RES, "01_pancancer", "enzyme_pancancer_stats.csv"))

# ---- 一、合并：优先 GTEx 匹配队列；CHOL 用 TCGA 正常样本补 ----
dd <- copy(b)
chol <- t[cancer == "CHOL" & !is.na(logFC)]
if (nrow(chol) > 0) dd <- rbind(dd, chol, fill = TRUE)

cancers <- c("ACC","BLCA","BRCA","CESC","CHOL","COAD","ESCA","GBM","HNSC","KICH",
             "KIRC","KIRP","LGG","LIHC","LUAD","LUSC","MESO","OV","PAAD","PCPG",
             "PRAD","READ","SARC","SKCM","STAD","THCA","UCEC","UCS","UVM")
cancers <- cancers[cancers %in% unique(dd$cancer)]
dd <- dd[cancer %in% cancers]
# 行序按原文 Fig 1D：HAT1 起、ATAT1 止，随后 HDAC1–11、SIRT1–7
ENZYME_ORDER <- c("HAT1","KAT2A","KAT2B","CREBBP","EP300","KAT5","KAT6A","KAT6B",
                  "KAT7","KAT8","CLOCK","KAT14","ESCO1","ESCO2","ATAT1",
                  "HDAC1","HDAC2","HDAC3","HDAC4","HDAC5","HDAC6","HDAC7","HDAC8",
                  "HDAC9","HDAC10","HDAC11","SIRT1","SIRT2","SIRT3","SIRT4",
                  "SIRT5","SIRT6","SIRT7")
dd[, enzyme := factor(gene, levels = rev(ENZYME_ORDER))]
dd[, cancer := factor(cancer, levels = cancers)]

# ---- 二、左侧条形：显著上调/下调的癌种数 ----
bar <- dd[, {
  # 显著口径：FDR<0.05 且 |logFC|>0.5（原文未给出左侧条形的阈值，
  # 此处用效应量门槛把"几乎全部癌种都显著"的 GTEx 对照情形收敛到可读范围）
  sig <- !is.na(fdr_diff) & fdr_diff < 0.05 & abs(logFC) > 0.5
  .(n_up = sum(sig & logFC > 0), n_down = sum(sig & logFC < 0),
    frac_up = sum(sig & logFC > 0) / length(cancers),
    frac_down = sum(sig & logFC < 0) / length(cancers))
}, by = .(gene, enzyme)]
bar[, `:=`(star_up = ifelse(frac_up > 0.25, "*", ""),
           star_down = ifelse(frac_down > 0.25, "*", ""))]

barlong <- melt(bar[, .(gene, enzyme, n_up, n_down)], id.vars = c("gene","enzyme"),
                variable.name = "dir", value.name = "n")
barlong[, dir := factor(dir, levels = c("n_down","n_up"), labels = c("DOWN","UP"))]

# ---- 三、主图 ----
fill_scale <- scale_fill_gradient2(low = "#8FCBB4", mid = "#FFFFFF", high = "#F5886B",
                                   midpoint = 0, limits = c(-2, 2), oob = scales::squish,
                                   name = "logFC")
p_main <- ggplot(dd, aes(x = cancer, y = enzyme)) +
  geom_tile(aes(fill = logFC), colour = "grey80", linewidth = 0.25) +
  geom_point(data = dd[!is.na(logrank_p) & logrank_p < 0.05],
             aes(size = logrank_p, colour = ifelse(HR > 1, "unfavorable", "favorable"))) +
  scale_colour_manual(values = c(favorable = "#D586B6", unfavorable = "#8298C1"),
                      name = "Prognostic impact") +
  scale_size_continuous(range = c(0.6, 4.2), trans = "log10",
                        breaks = c(0.05, 0.01, 0.001, 1e-06), name = "Log-rank p") +
  fill_scale +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) +
  theme_pub(8) +
  theme(axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5, size = 7.5),
        axis.text.y = element_text(size = 7.5,
                                   colour = ifelse(levels(dd$enzyme) %in% KAT, "#E08A2E", "#2F5EA8")),
        panel.grid = element_blank(),
        legend.key.height = unit(0.6, "lines"))

p_bar <- ggplot(barlong, aes(y = enzyme, x = n, fill = dir)) +
  geom_col(width = 0.8) +
  geom_text(data = bar, aes(y = enzyme, x = -0.4, label = star_up),
            inherit.aes = FALSE, colour = "#E8583B", size = 3.2, hjust = 1) +
  geom_text(data = bar, aes(y = enzyme, x = -0.4, label = star_down),
            inherit.aes = FALSE, colour = "#3E9E7F", size = 3.2, hjust = 1) +
  scale_fill_manual(values = c(UP = "#F5886B", DOWN = "#62BB9F"), name = "Regulation") +
  scale_x_continuous(expand = expansion(mult = c(0.35, 0.02))) +
  labs(x = "No. of cancer types", y = NULL) +
  theme_pub(8) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(), legend.position = "left")

p <- p_bar + p_main + plot_layout(widths = c(0.9, 3.1))
save_fig(p, "fig1D_pancancer_dotplot", w = 9.2, h = 8.2, dir = outdir)

fwrite(dd[, .(cancer, gene, logFC, fdr_diff, logrank_p, HR)],
       file.path(outdir, "fig1D_cell_values.csv"))
cat("Fig1D done\n")
