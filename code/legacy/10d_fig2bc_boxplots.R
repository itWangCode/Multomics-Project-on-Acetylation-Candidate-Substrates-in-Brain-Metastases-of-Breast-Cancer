# =============================================================================
# 10d_fig2bc_boxplots.R —— Fig 2B/2C：六维关联特征的组间比较
# 用途：把文献报道的酶–底物对（ASI）与随机蛋白对（ARI）在 NMI、GO BP/CC/MF、
#       PPI.NS、AS 六个特征上做箱线图，分乙酰转移酶与去乙酰化酶两张。
# 输入：results/05_fig2/features_pairs.csv
# 输出：results/05_fig2/fig2BC_feature_boxplots.pdf/png
# 依赖包：ggplot2、data.table、patchwork
# 关键口径：Wilcoxon 检验；显著性星号标在每组比较上方。
# =============================================================================

source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({ library(patchwork) })

OUT <- file.path(RES, "05_fig2")
fp <- fread(file.path(OUT, "features_pairs.csv"))
FEA <- c("NMI","BP","CC","MF","PPI.NS","AS")
lab <- c(NMI = "NMI", BP = "BP", CC = "CC", MF = "MF", PPI.NS = "PPI.NS", AS = "AS")

make_panel <- function(family, title) {
  d <- fp[enzyme %in% family]
  d[, grp := ifelse(label == 1, "ASI", "ARI")]
  long <- melt(d[, c("grp", FEA), with = FALSE], id.vars = "grp",
               variable.name = "feature", value.name = "value")
  long[, feature := factor(feature, levels = FEA, labels = lab[FEA])]
  p <- ggplot(long, aes(x = grp, y = value, fill = grp)) +
    geom_boxplot(width = 0.6, outlier.size = 0.4, linewidth = 0.3) +
    facet_wrap(~ feature, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = c(ASI = "#5FBFB0", ARI = "#F09A8B"), guide = "none") +
    labs(x = NULL, y = NULL, title = title) +
    theme_pub(8) +
    theme(strip.text = element_text(size = 7), plot.title = element_text(size = 8))
  # 每个 facet 加 Wilcoxon 星号
  ann <- long[, .(y = max(value, na.rm = TRUE) * 1.02,
                  p = tryCatch(wilcox.test(value ~ grp)$p.value, error = function(e) NA)),
              by = feature]
  ann[, star := ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**",
                     ifelse(p < 0.05, "*", "ns"))))]
  p + geom_text(data = ann, aes(x = 1.5, y = y, label = star), inherit.aes = FALSE,
                size = 2.6, vjust = 0)
}

pB <- make_panel(KAT, "Acetyltransferase (ASI1 vs ARI1)")
pC <- make_panel(KDAC, "Deacetylase (ASI2 vs ARI2)")
save_fig(pB / pC, "fig2BC_feature_boxplots", w = 9, h = 6, dir = OUT)
cat("Fig2B/C done\n")
