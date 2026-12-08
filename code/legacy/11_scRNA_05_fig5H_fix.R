# =============================================================================
# 11_scRNA_05_fig5H_fix.R —— 从已保存的 CellChat 对象重绘 Fig 5H
# 用途：CellChat 使用 nboot = 20 时 p 值为 nReject/nboot（最小非零 0.05），
#       主脚本首次运行版本的显著性判据为 p < 0.05，会退化为"全部非零 L-R"。
#       本脚本以 p <= 0.05 重算差异 L-R 并覆盖 fig5H。
# 输入：results/05_SCRNA → results/05_scRNA/fig5G_cellchat_object.rds
# 输出：results/05_scRNA/fig5H_lr_bubble.{pdf,png}
#       results/05_scRNA/fig5H_lr_differential.csv
#       results/05_scRNA/fig5H_lr_bubble_data.csv
#       logs/11_scRNA_05_fig5H_fix.log
# =============================================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(data.table)
  library(ggplot2)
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
LOG <- file.path(LOGS, "11_scRNA_05_fig5H_fix.log")
sink(LOG, split = TRUE)
on.exit(sink(), add = TRUE)
logmsg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "-", ..., "\n")

logmsg("START 11_scRNA_05_fig5H_fix.R")
cc <- readRDS(file.path(SC_RES, "fig5G_cellchat_object.rds"))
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
dfh$neglog10p <- -log10(pmax(pmin(dfh$pval_H, dfh$pval_L), 1e-4))

sel <- dfh$sig & (dfh$pathway %in% c("MK", "SPP1"))
top_diff <- dfh[dfh$sig, ]
top_diff <- head(top_diff[order(-abs(top_diff$log2FC_H_vs_L)), ], 20)
sel <- dfh$interaction_name %in% unique(c(dfh$interaction_name[sel],
                                          top_diff$interaction_name))
if (!any(sel)) {
  sel <- dfh$sig
  logmsg("no MK/SPP1 significant pairs; using all significant L-R")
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
  scale_size_area(max_size = 6, name = "-log10 p") +
  scale_colour_manual(values = c(MK = "#C51B7D", SPP1 = "#2166AC",
                                 Other = "grey60"), name = "Pathway") +
  labs(title = "Descriptive L-R probability ratios: substrate-module H/L to Myeloid",
       subtitle = sprintf("%d L-R pairs (p <= 0.05, pooled connection permutation)", nrow(dfp)),
       x = "log2 fold-change (H / L)", y = NULL) +
  theme_pub(8) +
  theme(axis.text.y = element_text(size = 6.5),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.2))
ggsave(file.path(SC_RES, "fig5H_lr_bubble.pdf"), pH, width = 6.8, height = 6.2,
       device = cairo_pdf)
ggsave(file.path(SC_RES, "fig5H_lr_bubble.png"), pH, width = 6.8, height = 6.2,
       dpi = 300)
logmsg("fig5H redrawn with", nrow(dfp), "L-R pairs; significant pairs:",
       sum(dfh$sig))
logmsg("DONE")
