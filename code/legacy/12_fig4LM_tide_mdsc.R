# =============================================================================
# 12_fig4LM_tide_mdsc.R —— 补 Fig 4L（TIDE 评分高低组比较）与 Fig 4M（AIScore vs MDSC）
# 用途：原文两面板都由 TIDE 网页工具给出（Methods 明写 tide.dfci.harvard.edu）。
#       网页工具无法离线批量调用，改用同一作者发布的官方实现 TIDEpy（pip 包 tidepy），
#       其输出同时含 TIDE 评分与 MDSC 分数，两个面板一次算完。
# 输入：TCGA-COAD TPM（本地 Xena 口径）、results/04_AIScore/riskscore.csv（AIScore）
# 输出：results/04_AIScore/fig4L_tide.*、fig4M_mdsc.*、tide_scores.csv、fig4LM_stats.csv
# 依赖包：data.table、ggplot2、ggpubr
# 口径：
#   - 高低分组按原文「队列内中位数」切分（riskscore.csv 里已经是这样分的 RS）；
#   - TIDE 组间比较用 Wilcoxon 秩和检验，MDSC 相关用 Spearman；
#   - 与原文差异记入偏离表：网页工具 → 同源官方实现 TIDEpy；癌种参数走 "Other"。
# =============================================================================

source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({ library(ggpubr); library(IOBR) })

OUT <- file.path(RES, "04_AIScore")
TMP <- file.path(TEMP)
dir.create(TMP, showWarnings = FALSE, recursive = TRUE)

# ---- 一、准备 TIDE 输入：全转录组 TPM（行 = 基因，列 = 样本）----
rs <- fread(file.path(OUT, "riskscore.csv"))
rs <- rs[cohort == "TCGA-COAD"]
tp <- read_tcga_tpm("COAD")
tp <- tp[tp$gene != "" & !duplicated(tp$gene), ]
samples <- intersect(rs$sample, setdiff(names(tp), "gene"))
cat("TCGA-COAD AIScore samples:", nrow(rs), " matched in TPM:", length(samples), "\n")
tp <- tp[, c("gene", samples)]
fwrite(tp, file.path(TMP, "tide_input_TCGA_COAD.tsv"), sep = "\t")

# ---- 二、调用 TIDEpy ----
py <- Sys.which("python")
if (py == "") stop("python not found on PATH")
st <- system2(py, shQuote(file.path(PROJ, "code", "legacy", "12b_tide_score.py")),
              stdout = TRUE, stderr = TRUE)
cat(paste(st, collapse = "\n"), "\n")
if (!file.exists(file.path(OUT, "tide_scores.csv"))) stop("TIDEpy did not produce tide_scores.csv")

tide <- fread(file.path(OUT, "tide_scores.csv"))
setnames(tide, old = names(tide)[1], new = "sample")
d <- merge(rs[, .(sample, RS)], tide, by = "sample")
d[, group := factor(ifelse(RS > median(RS), "AIScore high", "AIScore low"),
                    levels = c("AIScore low", "AIScore high"))]
cat("merged:", nrow(d), " samples; responders:", sum(d$Responder), "\n")

# ---- 三、Fig 4L：TIDE 评分组间比较 ----
pL <- ggboxplot(d, x = "group", y = "TIDE", fill = "group", width = 0.6,
                palette = c("#7FB3D5", "#E59866"), outlier.shape = NA) +
  geom_jitter(width = 0.18, size = 0.5, alpha = 0.45, colour = "grey25") +
  stat_compare_means(method = "wilcox.test", label = "p.format", size = 3.2) +
  labs(x = NULL, y = "TIDE score", title = "TIDE score by AIScore group") +
  theme_pub(9) + theme(legend.position = "none",
                       plot.title = element_text(size = 9))
save_fig(pL, "fig4L_tide", w = 3.6, h = 4, dir = OUT)

# ---- 四、Fig 4M：AIScore 与 MDSC 相关 ----
# MDSC 有三种常见口径：TIDE 输出自带 MDSC 列、IOBR 的 MDSC_Wang_et_al、
# IOBR 的 MDSC_Peng_et_al（ssGSEA）。三者都算，主图用 IOBR MDSC_Peng_et_al，
# 全部结果写 fig4M_mdsc_definitions.csv，避免只挑显著的那一个。
tp2 <- tp[tp$gene != "" & !duplicated(tp$gene), ]
m <- as.matrix(tp2[, rs$sample]); rownames(m) <- tp2$gene
m <- log2(m + 1)
data("signature_collection", package = "IOBR")
sig <- signature_collection[c("MDSC_Wang_et_al", "MDSC_Peng_et_al")]
sc <- calculate_sig_score(pdata = NULL, eset = m, signature = sig,
                          method = "ssgsea", mini_gene_count = 2)
d <- merge(d, sc[, c("ID", "MDSC_Wang_et_al", "MDSC_Peng_et_al")],
           by.x = "sample", by.y = "ID", all.x = TRUE)

defs <- rbindlist(lapply(c("MDSC", "MDSC_Wang_et_al", "MDSC_Peng_et_al"), function(v) {
  cc <- suppressWarnings(cor.test(d$RS, d[[v]], method = "spearman"))
  data.table(mdsc_definition = v, rho = round(cc$estimate, 4),
             P = signif(cc$p.value, 4), n = sum(!is.na(d[[v]])))
}))
fwrite(defs, file.path(OUT, "fig4M_mdsc_definitions.csv"))
print(defs)

d[, MDSC_plot := MDSC_Peng_et_al]
ct <- cor.test(d$RS, d$MDSC_plot, method = "spearman")
pM <- ggplot(d, aes(RS, MDSC_plot)) +
  geom_point(size = 0.9, alpha = 0.6, colour = "#5B7DB1") +
  geom_smooth(method = "lm", se = TRUE, colour = "#B03A2E", linewidth = 0.6) +
  annotate("text", x = min(d$RS), y = max(d$MDSC_plot, na.rm = TRUE),
           hjust = 0, vjust = 1, size = 2.9,
           label = sprintf("rho = %.2f, P = %.2g", ct$estimate, ct$p.value)) +
  labs(x = "AIScore", y = "MDSC score", title = "AIScore vs MDSC score") +
  theme_pub(9) + theme(plot.title = element_text(size = 9))
save_fig(pM, "fig4M_mdsc", w = 3.8, h = 3.6, dir = OUT)

# ---- 五、结论性数字落盘 ----
wt <- wilcox.test(TIDE ~ group, data = d)
resp <- d[, .(n = .N, responders = sum(Responder),
              responder_pct = round(100 * mean(Responder), 1)), by = group]
stats <- rbind(
  data.table(panel = "4L", metric = "TIDE median (low)", value = round(median(d[group == "AIScore low"]$TIDE), 3)),
  data.table(panel = "4L", metric = "TIDE median (high)", value = round(median(d[group == "AIScore high"]$TIDE), 3)),
  data.table(panel = "4L", metric = "Wilcoxon P (TIDE high vs low)", value = signif(wt$p.value, 4)),
  data.table(panel = "4L", metric = "responder_pct (low)", value = resp[group == "AIScore low"]$responder_pct),
  data.table(panel = "4L", metric = "responder_pct (high)", value = resp[group == "AIScore high"]$responder_pct),
  data.table(panel = "4M", metric = "Spearman rho (AIScore vs MDSC_Peng ssGSEA)", value = round(ct$estimate, 4)),
  data.table(panel = "4M", metric = "Spearman P", value = signif(ct$p.value, 4)),
  data.table(panel = "4M", metric = "n samples", value = nrow(d)))
fwrite(stats, file.path(OUT, "fig4LM_stats.csv"))
print(stats)
cat("Fig4L / Fig4M done\n")
