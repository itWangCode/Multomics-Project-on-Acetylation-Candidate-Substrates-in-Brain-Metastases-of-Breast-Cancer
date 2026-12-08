# =============================================================================
# 07a_fig4_unicox.R —— Fig 4A：110 个底物基因在 TCGA-COAD 的单因素 Cox
# 用途：对 110 个候选底物逐个做 OS 单因素 Cox，输出 HR/95%CI/P，
#       并绘制原文 Fig 4A 的森林图（仅展示 P<0.05 的基因，按 HR 排序）。
# 输入：data/processed/coad_TCGA.qs2
# 输出：results/04_AIScore/unicox_110.csv、fig4A_forest.pdf/png
# 依赖包：survival、ggplot2、data.table
# 关键口径：time 单位月；P<0.05 视为预后相关（原文筛出 35 个：26 个 HR>1、9 个 HR<1）。
# =============================================================================

source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({ library(qs2); library(survival) })

outdir <- file.path(RES, "04_AIScore"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
o <- qs_read(file.path(DATA, "processed", "coad_TCGA.qs2"))
expr <- o$expr; surv <- o$surv

# 只保留有生存信息的样本
idx <- match(surv$sample, colnames(expr))
ok <- !is.na(idx)
expr <- expr[, idx[ok], drop = FALSE]; surv <- surv[ok, ]

genes <- rownames(expr)
res <- rbindlist(lapply(genes, function(g) {
  d <- data.frame(time = surv$time, status = surv$status, x = as.numeric(expr[g, ]))
  fit <- tryCatch(coxph(Surv(time, status) ~ x, data = d), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  s <- summary(fit)
  data.table(gene = g, HR = s$coefficients[1, "exp(coef)"],
             lower = s$conf.int[1, "lower .95"], upper = s$conf.int[1, "upper .95"],
             p = s$coefficients[1, "Pr(>|z|)"])
}))
res[, fdr := p.adjust(p, "BH")]
setorder(res, p)
fwrite(res, file.path(outdir, "unicox_110.csv"))
cat("significant (P<0.05):", sum(res$p < 0.05),
    " HR>1:", sum(res$p < 0.05 & res$HR > 1),
    " HR<1:", sum(res$p < 0.05 & res$HR < 1), "\n")

# ---- 森林图：显著基因，按 HR 降序，风险/保护分色 ----
sig <- res[p < 0.05]
sig[, direction := ifelse(HR > 1, "Risk", "Protective")]
sig[, gene := factor(gene, levels = gene[order(HR)])]

p <- ggplot(sig, aes(x = HR, y = gene)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0,
                 colour = ifelse(sig$HR > 1, "#C0392B", "#2E86C1")) +
  geom_point(aes(fill = direction), shape = 22, size = 2.4, colour = "white") +
  scale_fill_manual(values = c(Risk = "#C0392B", Protective = "#2E86C1"), name = NULL) +
  scale_x_log10() +
  labs(x = "Hazard Ratio (log scale)", y = NULL) +
  theme_pub(8) +
  theme(panel.grid.major.y = element_line(colour = "grey90"),
        legend.position = "top")
save_fig(p, "fig4A_forest", w = 5.4, h = 8, dir = outdir)

# 供建模使用的候选基因（P<0.05）
fwrite(sig[, .(gene, HR, p)], file.path(outdir, "candidate_genes.csv"))
cat("Fig4A done\n")
