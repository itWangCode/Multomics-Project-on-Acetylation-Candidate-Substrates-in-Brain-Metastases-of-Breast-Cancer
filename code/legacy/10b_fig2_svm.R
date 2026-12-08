# =============================================================================
# 10b_fig2_svm.R —— Fig 2D–2M：SMOTE + SVM 的 ASI 预测模型与候选底物
# 用途：用六维特征训练乙酰转移酶/去乙酰化酶两个 SVM 分类器，做两轮内部验证
#       （随机 85/15 划分；留出两个酶），输出 ROC、得分分布与候选对，
#       并取两类酶的候选底物交集作为最终 110 底物的本复现版本。
# 输入：results/05_fig2/features_pairs.csv、candidate_features_raw.csv
# 输出：results/05_fig2/fig2D_M_*.pdf/png、roc_metrics.csv、predicted_pairs.csv、
#       candidate_substrates.csv
# 依赖包：e1071、smotefamily、pROC、ggplot2
# 关键参数：SVM 径向核；C 与 gamma 在训练集内网格搜索；SMOTE 仅在训练集内做；
#           候选阈值 SVM score > 0.9（原文口径，作为排序阈值而非概率）。
# =============================================================================

stop("Unsafe historical AS/SMOTE validation disabled. Use audit_bulk/asi_validation.py with the legacy feature directory.")
source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({
  library(e1071); library(smotefamily); library(pROC); library(ggvenn); library(patchwork)
})
set.seed(42)
OUT <- file.path(RES, "05_fig2")
FEA <- c("NMI","BP","CC","MF","PPI.NS","AS")

fp <- fread(file.path(OUT, "features_pairs.csv"))
cf <- fread(file.path(OUT, "candidate_features_raw.csv"))
fp <- fp[complete.cases(fp[, ..FEA])]
cf <- cf[complete.cases(cf[, ..FEA])]
cat("training pairs:", nrow(fp), " candidates:", nrow(cf), "\n")

# ---- 一、两轮验证 ----
fit_eval <- function(train, test, tag) {
  # SMOTE 只在训练集内部做
  sm <- SMOTE(train[, ..FEA], train$label, K = 5, dup_size = 2)
  tr <- sm$data; names(tr)[ncol(tr)] <- "label"; tr$label <- as.factor(tr$label)
  tst <- test[, ..FEA]; tst$label <- as.factor(test$label)
  # 网格搜索 C/gamma
  tune_fit <- try(tune(svm, label ~ ., data = tr, kernel = "radial",
                       ranges = list(cost = c(0.1, 1, 10, 100),
                                     gamma = c(0.01, 0.1, 1)), scale = TRUE),
                  silent = TRUE)
  if (inherits(tune_fit, "try-error")) {
    fit <- svm(label ~ ., data = tr, kernel = "radial", cost = 1, gamma = 0.1, probability = TRUE)
  } else {
    # tune() 返回的模型未开启 probability，需按最优参数重新拟合
    bm <- tune_fit$best.model
    fit <- svm(label ~ ., data = tr, kernel = "radial",
               cost = bm$cost, gamma = bm$gamma, probability = TRUE)
  }
  pr <- predict(fit, tst, probability = TRUE)
  prob <- attr(pr, "probabilities")[, "1"]
  roc_obj <- roc(as.numeric(as.character(tst$label)), prob, quiet = TRUE)
  # 训练集 AUC 另算，避免把测试 AUC 当作训练 AUC 汇报
  pr_tr <- predict(fit, tr[, ..FEA], probability = TRUE)
  prob_tr <- attr(pr_tr, "probabilities")[, "1"]
  roc_tr <- roc(as.numeric(as.character(tr$label)), prob_tr, quiet = TRUE)
  list(fit = fit, roc = roc_obj, roc_train = roc_tr, prob = prob, test = test, tag = tag)
}

# 轮 1：随机 85/15
idx <- sample(nrow(fp), 0.85 * nrow(fp))
r1 <- fit_eval(fp[idx], fp[-idx], "Random split")

# 轮 2：留出两个酶
held <- c("EP300", "HDAC1")
r2 <- fit_eval(fp[!enzyme %in% held], fp[enzyme %in% held], "Enzyme-exclusion")

rocs <- data.table(
  round = c("Train (random split)","Test (random split)","Train (enzyme-exclusion)","Test (enzyme-exclusion)"),
  auc = c(as.numeric(r1$roc_train$auc), as.numeric(r1$roc$auc),
          as.numeric(r2$roc_train$auc), as.numeric(r2$roc$auc))
)
fwrite(rocs, file.path(OUT, "roc_metrics.csv"))

roc_plot <- function(r, title) {
  d <- data.frame(spec = r$roc$specificities, sens = r$roc$sensitivities)
  ggplot(d, aes(x = 1 - spec, y = sens)) +
    geom_line(colour = "#E8755E", linewidth = 0.8) +
    geom_abline(linetype = "dashed", colour = "grey60") +
    annotate("text", x = 0.65, y = 0.15, label = sprintf("AUC = %.2f", as.numeric(r$roc$auc)), size = 3) +
    coord_equal() + labs(x = "Specificity", y = "Sensitivity", title = title) +
    scale_x_reverse(limits = c(1, 0)) + theme_pub(9)
}
pD <- roc_plot(r1, "Random split")
pE <- roc_plot(r2, "Enzyme exclusion")
save_fig(pD | pE, "fig2DE_roc", w = 7, h = 3.4, dir = OUT)

# ---- 二、得分分布（Fig 2F/2G）----
score_of <- function(fit, dt) {
  pr <- predict(fit, dt[, ..FEA], probability = TRUE)
  as.numeric(attr(pr, "probabilities")[, "1"])
}
fp[, score := score_of(r1$fit, fp)]
dens <- rbind(fp[label == 1, .(score, group = "ASI")],
              fp[label == 0, .(score, group = "ARI")])
pF <- ggplot(dens, aes(score, fill = group, colour = group)) +
  geom_density(alpha = 0.4, linewidth = 0.5) +
  scale_fill_manual(values = c(ASI = "#5FBFB0", ARI = "#F09A8B"), name = NULL) +
  scale_colour_manual(values = c(ASI = "#2E9C8A", ARI = "#D9644E"), name = NULL) +
  geom_vline(xintercept = c(0.25, 0.75), linetype = "dashed", colour = "grey50") +
  labs(x = "SVM prediction score", y = "Density") + theme_pub(9)
save_fig(pF, "fig2F_score_density", w = 5, h = 3.6, dir = OUT)

# ---- 三、候选对预测（Fig 2H/2I,J/K,L/M）----
cf[, score := score_of(r1$fit, cf)]
cf[, pred := ifelse(score > 0.9, 1, 0)]
fwrite(cf, file.path(OUT, "predicted_pairs.csv"))

ratio <- data.table(
  group = c("ASI1","ARI1","ASI2","ARI2"),
  ratio = c(mean(cf[enzyme %in% KAT]$score > 0.5),
            mean(fp[enzyme %in% KAT & label == 0]$score > 0.5),
            mean(cf[enzyme %in% KDAC]$score > 0.5),
            mean(fp[enzyme %in% KDAC & label == 0]$score > 0.5))
)
pI <- ggplot(ratio, aes(x = ratio, y = group, fill = group)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c(ASI1 = "#3FB3A3", ARI1 = "#F2A08F", ASI2 = "#3FB3A3", ARI2 = "#F2A08F"),
                    guide = "none") +
  labs(x = "Ratio(Prob>0.5)", y = NULL) + theme_pub(9)
save_fig(pI, "fig2HI_ratio", w = 4, h = 2.6, dir = OUT)

# 各酶候选底物数
cnt <- cf[pred == 1, .N, by = enzyme][order(-N)]
pJ <- ggplot(cnt, aes(x = N, y = reorder(enzyme, N))) + geom_col(fill = "#7FC8AE") +
  labs(x = "Count of candidate substrates", y = NULL) + theme_pub(8)
save_fig(pJ, "fig2JK_substrate_count", w = 5, h = 4.5, dir = OUT)

# 两类酶候选底物交集（Fig 2M）
at_sub <- unique(cf[enzyme %in% KAT & pred == 1]$substrate)
kd_sub <- unique(cf[enzyme %in% KDAC & pred == 1]$substrate)
rep_at <- unique(fp[enzyme %in% KAT & label == 1]$substrate)
rep_kd <- unique(fp[enzyme %in% KDAC & label == 1]$substrate)
sets_pred <- list(`AT substrates` = at_sub, `KDAC substrates` = kd_sub)
pM <- ggvenn(sets_pred, fill_color = c("#F8B7AE","#C7B8E8"), stroke_size = 0.4, set_name_size = 3.5) +
  ggtitle("Predicted")
save_fig(pM, "fig2M_venn_predicted", w = 4.2, h = 3.6, dir = OUT)

final_sub <- intersect(at_sub, kd_sub)
fwrite(data.table(substrate = final_sub), file.path(OUT, "candidate_substrates.csv"))
cat("candidate substrates (AT∩KDAC):", length(final_sub),
    " AT:", length(at_sub), " KDAC:", length(kd_sub), "\n")

# 与原文 Data S8 的一致性核对（仅记录，不替代本结果）
s8 <- fread(file.path(INPUT, "derived", "DataS8.csv"))
cat("overlap with paper's 110 substrates:", length(intersect(final_sub, unique(s8$Substrate))), "\n")
cat("10b done\n")
