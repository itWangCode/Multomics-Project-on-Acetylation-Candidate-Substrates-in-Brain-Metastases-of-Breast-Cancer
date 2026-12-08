# =============================================================================
# 01_pancancer_enzyme.R —— 33 个乙酰化相关酶的泛癌表达差异与预后（Fig 1D 数据）
# 用途：逐癌种计算酶在肿瘤 vs 正常间的表达差异（limma logFC）与
#       基于中位表达的 OS log-rank P 及预后方向，产出 Fig 1D 的底表。
# 输入：<PANCAN>/TCGAdata_TPM/TCGA-*.txt、<PANCAN>/OS.txt
# 输出：results/01_pancancer/enzyme_pancancer_stats.csv（长表）
#        results/01_pancancer/enzyme_pancancer_tidy.csv（表达长表，供后续图复用）
# 依赖包：limma、survival、data.table
# 关键口径：表达取 log2(TPM+1)；差异分析 limma；生存按中位表达二分 + log-rank。
# 与原文差异：原文用 TCGAbiolinks 下载的归一化 bulk mRNA，本处用本地 TCGA TPM
#             配套矩阵（Xena 口径），差异记录于 plan/analysis_plan.md。
# =============================================================================

source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({
  library(limma)
  library(survival)
})

set.seed(42)
outdir <- file.path(RES, "01_pancancer")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

os <- read_surv("OS")

stats_list <- list()
tidy_list  <- list()

for (cn in CANCERS33) {
  dt <- tryCatch(read_tcga_tpm(cn, genes = ENZYMES), error = function(e) NULL)
  if (is.null(dt) || nrow(dt) == 0) {
    message("skip ", cn, " (no file or no enzyme rows)")
    next
  }
  type <- attr(dt, "sample_type")
  smp  <- names(type)
  mat  <- as.matrix(dt[, smp, drop = FALSE])
  rownames(mat) <- dt$gene
  mat <- log2(mat + 1)

  # 表达长表（后续 Fig 3 / 复用）
  tidy_list[[cn]] <- data.table(
    cancer = cn,
    sample = rep(smp, each = nrow(mat)),
    gene   = rep(rownames(mat), times = ncol(mat)),
    expr   = as.vector(mat),
    type   = rep(unname(type), each = nrow(mat))
  )

  # ---- 差异表达：limma（肿瘤 vs 正常）----
  res <- NULL
  if (sum(type == "Tumor") >= 3 && sum(type == "Normal") >= 3) {
    grp <- factor(type, levels = c("Normal", "Tumor"))
    design <- model.matrix(~ grp)
    fit <- eBayes(lmFit(mat, design))
    tt <- topTable(fit, coef = "grpTumor", number = Inf, sort.by = "none")
    res <- data.table(gene = rownames(tt), logFC = tt$logFC,
                      p_diff = tt$P.Value, fdr_diff = tt$adj.P.Val)
  } else {
    res <- data.table(gene = rownames(mat), logFC = NA_real_,
                      p_diff = NA_real_, fdr_diff = NA_real_)
  }

  # ---- 生存：中位表达二分 + log-rank ----
  tum_smp <- smp[type == "Tumor"]
  pid <- substr(tum_smp, 1, 12)
  os_sub <- os[match(pid, os$ID), ]
  ok <- !is.na(os_sub$status) & !is.na(os_sub$time) & os_sub$time > 0

  surv_rows <- lapply(rownames(mat), function(g) {
    x <- mat[g, tum_smp]
    keep <- ok & !is.na(x)
    if (sum(keep) < 20 || length(unique(x[keep])) < 2) {
      return(data.table(gene = g, logrank_p = NA_real_, HR = NA_real_,
                        n_tumor = sum(keep)))
    }
    grp <- ifelse(x[keep] > median(x[keep]), "High", "Low")
    d <- data.frame(time = os_sub$time[keep], status = os_sub$status[keep],
                    grp = factor(grp, levels = c("Low", "High")))
    lr <- survdiff(Surv(time, status) ~ grp, data = d)
    p  <- pchisq(lr$chisq, df = 1, lower.tail = FALSE)
    cx <- coxph(Surv(time, status) ~ grp, data = d)
    data.table(gene = g, logrank_p = p, HR = exp(coef(cx))[[1]],
               n_tumor = sum(keep))
  })
  sv <- rbindlist(surv_rows)

  m <- merge(res, sv, by = "gene", all.x = TRUE)
  m[, cancer := cn]
  stats_list[[cn]] <- m
  message(sprintf("%s: tumor=%d normal=%d", cn,
                  sum(type == "Tumor"), sum(type == "Normal")))
}

stats <- rbindlist(stats_list, fill = TRUE)
setcolorder(stats, c("cancer", "gene", "logFC", "p_diff", "fdr_diff",
                     "logrank_p", "HR", "n_tumor"))
fwrite(stats, file.path(outdir, "enzyme_pancancer_stats.csv"))

tidy <- rbindlist(tidy_list)
fwrite(tidy, file.path(outdir, "enzyme_pancancer_tidy.csv"))

cat("done. cancers:", length(unique(stats$cancer)), " rows:", nrow(stats), "\n")
