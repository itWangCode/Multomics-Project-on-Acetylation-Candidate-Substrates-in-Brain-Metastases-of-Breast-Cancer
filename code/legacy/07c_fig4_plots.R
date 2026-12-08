# Cached legacy predictions lack leakage-free model selection evidence.
# Use audit_bulk/run_coad_validation.R to generate a locked model and held-out metrics.
stop("Legacy multi-model figure generation disabled: use the audited training-only CV pipeline.")
# =============================================================================
# 07c_fig4_plots.R —— Fig 4B–4K：AIScore 的模型评价、生存与临床关联
# 用途：1) 逐模型逐队列计算 C-index，绘 Fig 4B 热图；
#       2) 重新拟合最优模型（LASSO + RSF），输出 Fig 4C 三张小图；
#       3) 最优模型风险评分 → Fig 4D–G KM（TCGA OS、GSE29621 OS、GSE17536 OS/DFS）；
#       4) Fig 4H–J 临床特征卡方环形图；5) Fig 4K 模型基因 Reactome 富集。
# 输入：results/04_AIScore/ml_res.qs2、model_input.rds、data/processed/coad_*.qs2
# 输出：results/04_AIScore/fig4B_cindex.*、fig4C_lasso_rsf.*、fig4D_G_km.*、
#       fig4H_J_rings.*、fig4K_reactome.*、cindex_all_models.csv、riskscore.csv
# 依赖包：survival、glmnet、randomForestSRC、ComplexHeatmap、ReactomePA、clusterProfiler
# 关键口径：C-index 用 survival::concordance（风险分越高预后越差）；
#           分组按各队列中位 AIScore（原文口径）。
# =============================================================================

source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({
  library(qs2); library(survival); library(glmnet); library(randomForestSRC)
  library(ComplexHeatmap); library(circlize); library(ReactomePA)
  library(clusterProfiler); library(org.Hs.eg.db); library(patchwork)
  library(survminer)
})
set.seed(42)
OUT <- file.path(RES, "04_AIScore")
ml  <- qs_read(file.path(OUT, "ml_res.qs2"))$riskscore
dat <- readRDS(file.path(OUT, "model_input.rds"))

# ---- 一、C-index ----
# C-index 口径与 Mime1 内部一致：先 coxph(Surv ~ RS)，再取 summary()$concordance[1]；
# 该写法按模型拟合系数自动定方向，数值恒 >=0.5（survival::concordance(~RS) 的
# 默认方向是「分数越高生存越长」，与本处风险分方向相反，不能直接用）。
cidx <- function(df) {
  d <- df[is.finite(df$RS) & is.finite(df$OS.time) & df$OS.time > 0, ]
  if (nrow(d) < 20 || length(unique(d$OS)) < 2) return(NA_real_)
  cc <- try(survival::concordance(Surv(OS.time, OS) ~ RS,
                                  data = d, reverse = TRUE), silent = TRUE)
  if (inherits(cc, "try-error")) return(NA_real_)
  as.numeric(cc$concordance)
}

# 统一风险分方向：仅以训练集与生存时间的关系定符号（外部队列不参与定向），
# 保证「AIScore 高 = 预后差」在三个队列里方向一致。
.orient <- function(df, flip) if (flip) transform(df, RS = -RS) else df
ci <- rbindlist(lapply(names(ml), function(nm) {
  r <- ml[[nm]]
  data.table(model = nm, TCGA = cidx(r$train),
             GSE29621 = cidx(r$vali1), GSE17536 = cidx(r$vali2))
}))
ci[, mean_c := rowMeans(.SD, na.rm = TRUE), .SDcols = c("TCGA","GSE29621","GSE17536")]
ci[, model_selection_eligible := FALSE]
setorder(ci, model)
fwrite(ci, file.path(OUT, "cindex_all_models.csv"))
cat("models:", nrow(ci), " top:", ci$model[1], " mean C:", round(ci$mean_c[1], 3), "\n")

# ---- Fig 4B：Top30 热图 ----
top <- ci[1:min(30, .N)]
mat <- as.matrix(top[, .(TCGA, GSE29621, GSE17536)])
rownames(mat) <- top$model
col_fun <- colorRamp2(c(0.4, 0.6, 0.8), c("#E8F3F1", "#7FBFB0", "#1F6F5C"))
pB <- Heatmap(mat, name = "C-index", col = col_fun, cluster_rows = FALSE,
              cluster_columns = FALSE, row_names_side = "left",
              row_names_gp = gpar(fontsize = 6.5),
              column_names_rot = 0, column_names_centered = TRUE,
              cell_fun = function(j, i, x, y, w, h, fill)
                grid.text(sprintf("%.3f", mat[i, j]), x, y, gp = gpar(fontsize = 6)),
              width = unit(6, "cm"), height = unit(11, "cm"))
pdf(file.path(OUT, "fig4B_cindex.pdf"), width = 6.5, height = 6)
draw(pB); dev.off()
png(file.path(OUT, "fig4B_cindex.png"), width = 1950, height = 1800, res = 300)
draw(pB); dev.off()

# ---- 二、最优模型 LASSO + RSF ----
# 原文最优组合为 Lasso + RSF，此处固定该组合以复现 Fig 4C/D–G
best <- "Lasso + RSF"
if (!best %in% names(ml)) best <- ci$model[1]
cat("using model:", best, "\n")

tr <- dat$train
X <- as.matrix(tr[, -(1:3)]); y <- Surv(tr$OS.time, tr$OS)

# LASSO 交叉验证曲线
cvfit <- cv.glmnet(X, y, family = "cox", alpha = 1, nfolds = 10)
pdf(file.path(OUT, "fig4C_lasso_rsf.pdf"), width = 12, height = 3.6)
par(mfrow = c(1, 3))
plot(cvfit)
coefs <- as.matrix(coef(cvfit, s = "lambda.min"))
sel <- rownames(coefs)[coefs[, 1] != 0]
cat("LASSO selected genes:", length(sel), "\n")

# RSF 误差曲线 + OOB 重要性（在 LASSO 选中基因上）
d2 <- data.frame(OS.time = tr$OS.time, OS = tr$OS,
                 X[, intersect(sel, colnames(X)), drop = FALSE])
rf <- rfsrc(Surv(OS.time, OS) ~ ., data = d2, ntree = 1000, nodesize = 5,
            splitrule = "logrank", importance = TRUE)
plot(rf, main = "RSF error rate")
imp <- data.frame(gene = names(rf$importance), vimp = as.numeric(rf$importance))
imp <- imp[order(-imp$vimp), ]
barplot(rev(head(imp$vimp, 15)), names.arg = rev(head(imp$gene, 15)),
        horiz = TRUE, las = 1, cex.names = 0.7, main = "Variable importance", xlab = "VIMP")
dev.off()
png(file.path(OUT, "fig4C_lasso_rsf.png"), width = 3600, height = 1080, res = 300)
par(mfrow = c(1, 3)); plot(cvfit); plot(rf, main = "RSF error rate")
barplot(rev(head(imp$vimp, 15)), names.arg = rev(head(imp$gene, 15)), horiz = TRUE,
        las = 1, cex.names = 0.7, main = "Variable importance", xlab = "VIMP")
dev.off()
fwrite(imp, file.path(OUT, "rsf_importance.csv"))
fwrite(data.table(gene = sel), file.path(OUT, "lasso_genes.csv"))

# ---- 三、KM（Fig 4D–G）：用已算好的最优模型风险分 ----
km_plot <- function(df, time_col = "OS.time", status_col = "OS", title = "") {
  d <- data.frame(time = df[[time_col]], status = df[[status_col]], RS = df$RS)
  d <- d[is.finite(d$time) & d$time > 0 & is.finite(d$RS) & !is.na(d$status), ]
  d$group <- factor(ifelse(d$RS > median(d$RS), "AIScore-high", "AIScore-low"),
                    levels = c("AIScore-low","AIScore-high"))
  fit <- survfit(Surv(time, status) ~ group, data = d)
  p <- pchisq(survdiff(Surv(time, status) ~ group, data = d)$chisq, 1, lower.tail = FALSE)
  ggsurvplot(fit, data = d, pval = sprintf("p = %.3f", p), risk.table = FALSE,
             legend.title = "", palette = c("#E7A02C", "#4F7DB5"),
             xlab = "Time in months", ylab = "Overall Survival",
             censor = FALSE, size = 0.8, ggtheme = theme_pub(9))$plot +
    ggtitle(title) + theme(legend.position = c(0.7, 0.85))
}
r <- ml[[best]]
flip <- suppressWarnings(cor(r$train$RS, r$train$OS.time, method = "spearman",
                             use = "complete.obs")) > 0
r <- lapply(r, .orient, flip = flip)
pD <- km_plot(r$train, title = "TCGA-COAD (OS)")
pE <- km_plot(r$vali1, title = "GSE29621 (OS)")
pF <- km_plot(r$vali2, title = "GSE17536 (OS)")
# Mime 输出的风险评分表只带 OS 列，DFS 需按样本 ID 从预处理对象取回
g2 <- qs_read(file.path(DATA, "processed", "coad_GSE17536.qs2"))$surv
r2 <- copy(r$vali2)
r2$dfs_time   <- g2$dfs_time[match(r2$ID, g2$sample)]
r2$dfs_status <- g2$dfs_status[match(r2$ID, g2$sample)]
pG <- km_plot(r2, time_col = "dfs_time", status_col = "dfs_status",
              title = "GSE17536 (DFS)")
p_km <- (pD | pE) / (pF | pG)
save_fig(p_km, "fig4D_G_km", w = 8, h = 7.5, dir = OUT)

fwrite(rbind(
  data.table(cohort = "TCGA-COAD", sample = r$train$ID, RS = r$train$RS,
             time = r$train$OS.time, status = r$train$OS),
  data.table(cohort = "GSE29621", sample = r$vali1$ID, RS = r$vali1$RS,
             time = r$vali1$OS.time, status = r$vali1$OS),
  data.table(cohort = "GSE17536", sample = r$vali2$ID, RS = r$vali2$RS,
             time = r$vali2$OS.time, status = r$vali2$OS)),
  file.path(OUT, "riskscore.csv"))

# ---- 四、Fig 4K：模型基因 Reactome ----
model_genes <- intersect(sel, colnames(X))
eg <- bitr(model_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
rp <- enrichPathway(eg$ENTREZID, organism = "human", pvalueCutoff = 1, qvalueCutoff = 1,
                    readable = TRUE)
kdf <- as.data.frame(rp)
kdf <- kdf[order(kdf$p.adjust), ][1:min(10, nrow(kdf)), ]
kdf$Description <- factor(kdf$Description, levels = rev(kdf$Description))
pK <- ggplot(kdf, aes(x = -log10(p.adjust), y = Description, fill = -log10(p.adjust))) +
  geom_col() + scale_fill_gradient(low = "#BDD7E7", high = "#2171B5", name = "-log10(FDR)") +
  labs(x = "-log10(FDR)", y = NULL) + theme_pub(9)
save_fig(pK, "fig4K_reactome", w = 6, h = 3.8, dir = OUT)
fwrite(as.data.frame(rp), file.path(OUT, "reactome_model_genes.csv"))
cat("Fig4 B-K done\n")
