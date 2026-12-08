# =============================================================================
# 10e_fig2FG_reported.R —— 补 Fig 2F/2G（按酶家族分开建模的得分密度）与 Fig 2L（报道底物 Venn）
# 用途：原文 ASI1/ASI2 是两个独立模型。10b 为节省时间只训练了一个合并模型，
#       这里按乙酰转移酶（AT）与去乙酰化酶（KDAC）分别训练，重画 F/G 与 H/I；
#       并用 Data S3/S4 的报道底物画 L（reported Venn）。
# 输入：results/05_fig2/features_pairs.csv、inputs/derived/DataS3.csv、DataS4.csv
# 输出：results/05_fig2/fig2F_score_density_AT.*、fig2G_score_density_KDAC.*、
#       fig2HI_ratio_family.*、fig2L_venn_reported.*
# 依赖包：e1071、smotefamily、ggplot2、ggvenn、patchwork
# 口径：与 10b 相同的六维特征与 SMOTE+SVM；每个家族内单独做 SMOTE 与网格搜索。
# =============================================================================

stop("Unsafe legacy in-sample SVM refitting disabled; use audit_bulk/asi_validation.py held-out validation.")
source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({
  library(e1071); library(smotefamily); library(ggvenn); library(patchwork)
})
set.seed(42)
OUT <- file.path(RES, "05_fig2")
FEA <- c("NMI","BP","CC","MF","PPI.NS","AS")
fp <- fread(file.path(OUT, "features_pairs.csv"))
fp <- fp[complete.cases(fp[, ..FEA])]

fit_family <- function(family) {
  d <- fp[enzyme %in% family]
  sm <- SMOTE(d[, ..FEA], d$label, K = 5, dup_size = 2)
  tr <- sm$data; names(tr)[ncol(tr)] <- "label"; tr$label <- as.factor(tr$label)
  tune_fit <- try(tune(svm, label ~ ., data = tr, kernel = "radial", scale = TRUE,
                       ranges = list(cost = c(0.1, 1, 10, 100), gamma = c(0.01, 0.1, 1))),
                  silent = TRUE)
  if (inherits(tune_fit, "try-error"))
    return(svm(label ~ ., data = tr, kernel = "radial", cost = 1, gamma = 0.1, probability = TRUE))
  bm <- tune_fit$best.model
  svm(label ~ ., data = tr, kernel = "radial", cost = bm$cost, gamma = bm$gamma, probability = TRUE)
}

score <- function(fit, dt) {
  pr <- predict(fit, dt[, ..FEA], probability = TRUE)
  as.numeric(attr(pr, "probabilities")[, "1"])
}

dens_plot <- function(fit, family, title) {
  d <- fp[enzyme %in% family]
  d[, score := score(fit, d)]
  dd <- rbind(d[label == 1, .(score, group = "ASI")],
              d[label == 0, .(score, group = "ARI")])
  ggplot(dd, aes(score, fill = group, colour = group)) +
    geom_density(alpha = 0.4, linewidth = 0.5) +
    scale_fill_manual(values = c(ASI = "#5FBFB0", ARI = "#F09A8B"), name = NULL) +
    scale_colour_manual(values = c(ASI = "#2E9C8A", ARI = "#D9644E"), name = NULL) +
    geom_vline(xintercept = c(0.25, 0.75), linetype = "dashed", colour = "grey50") +
    labs(x = "SVM prediction score", y = "Density", title = title) +
    theme_pub(9) + theme(plot.title = element_text(size = 8))
}

fit_at <- fit_family(KAT); fit_kd <- fit_family(KDAC)
pF <- dens_plot(fit_at, KAT, "Acetyltransferase model (ASI1 vs ARI1)")
pG <- dens_plot(fit_kd, KDAC, "Deacetylase model (ASI2 vs ARI2)")
save_fig(pF, "fig2F_score_density_AT", w = 4.6, h = 3.4, dir = OUT)
save_fig(pG, "fig2G_score_density_KDAC", w = 4.6, h = 3.4, dir = OUT)

# ---- H/I：两家族内 prob>0.5 比例 ----
ratio <- rbind(
  data.table(group = "ASI1", ratio = mean(score(fit_at, fp[enzyme %in% KAT])[fp[enzyme %in% KAT]$label == 1] > 0.5)),
  data.table(group = "ARI1", ratio = mean(score(fit_at, fp[enzyme %in% KAT])[fp[enzyme %in% KAT]$label == 0] > 0.5)),
  data.table(group = "ASI2", ratio = mean(score(fit_kd, fp[enzyme %in% KDAC])[fp[enzyme %in% KDAC]$label == 1] > 0.5)),
  data.table(group = "ARI2", ratio = mean(score(fit_kd, fp[enzyme %in% KDAC])[fp[enzyme %in% KDAC]$label == 0] > 0.5))
)
pH <- ggplot(ratio, aes(x = ratio, y = group, fill = group)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c(ASI1 = "#3FB3A3", ARI1 = "#F2A08F", ASI2 = "#3FB3A3", ARI2 = "#F2A08F"),
                    guide = "none") +
  labs(x = "Ratio(Prob>0.5)", y = NULL) + theme_pub(9)
save_fig(pH, "fig2HI_ratio_family", w = 4, h = 2.6, dir = OUT)

# ---- L：报道底物的 Venn（AT vs KDAC）----
s3 <- fread(file.path(INPUT, "derived", "DataS3.csv"))
s4 <- fread(file.path(INPUT, "derived", "DataS4.csv"))
rep_at <- unique(s3[[2]]); rep_kd <- unique(s4[[2]])
pL <- ggvenn(list(`AT substrates` = rep_at, `KDAC substrates` = rep_kd),
             fill_color = c("#F8B7AE","#C7B8E8"), stroke_size = 0.4, set_name_size = 3.5) +
  ggtitle("Reported")
save_fig(pL, "fig2L_venn_reported", w = 4.2, h = 3.6, dir = OUT)
cat("Fig2F/G/H/I/L done; reported AT:", length(rep_at), " KDAC:", length(rep_kd),
    " overlap:", length(intersect(rep_at, rep_kd)), "\n")
