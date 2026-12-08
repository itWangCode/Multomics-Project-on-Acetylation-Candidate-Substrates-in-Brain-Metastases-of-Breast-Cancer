# =============================================================================
# 02_bind_tn_stats.R —— 用 TCGA+GTEx 合并矩阵补足正常样本，计算 Fig 1D 底表
# 用途：TCGA 自身正常样本不足的癌种（LGG/SARC/SKCM 等），按原文做法用 GTEx
#       对应组织作为正常对照，逐癌种算酶的表达差异（limma）与预后（OS log-rank）。
# 输入：<PANCAN>/bind_TPM/<CANCER>_bind_TPM.txt、<PANCAN>/OS.txt
# 输出：results/01_pancancer/enzyme_pancancer_bind_stats.csv
# 依赖包：limma、survival、data.table
# 关键口径：表达 log2(TPM+1)；正常 = GTEx（barcode 以 GTEX 开头）；
#           生存分析只用 TCGA 肿瘤样本，按中位表达二分。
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

bind_cancers <- sub("_bind_TPM\\.txt$", "", list.files(file.path(PANCAN, "bind_TPM"),
                                                       pattern = "_bind_TPM\\.txt$"))
res_list <- list()

for (cn in bind_cancers) {
  dt <- tryCatch(read_bind_tpm(cn, genes = ENZYMES), error = function(e) NULL)
  if (is.null(dt) || nrow(dt) == 0) next
  type <- attr(dt, "sample_type")
  smp  <- names(type)
  mat  <- log2(as.matrix(dt[, smp, drop = FALSE]) + 1)
  rownames(mat) <- dt$gene

  # ---- 差异：肿瘤 vs GTEx 正常 ----
  de <- NULL
  if (sum(type == "Tumor") >= 3 && sum(type == "Normal") >= 3) {
    grp <- factor(type, levels = c("Normal", "Tumor"))
    fit <- eBayes(lmFit(mat, model.matrix(~ grp)))
    tt  <- topTable(fit, coef = "grpTumor", number = Inf, sort.by = "none")
    de  <- data.table(gene = rownames(tt), logFC = tt$logFC,
                      p_diff = tt$P.Value, fdr_diff = tt$adj.P.Val)
  } else {
    de <- data.table(gene = rownames(mat), logFC = NA_real_,
                     p_diff = NA_real_, fdr_diff = NA_real_)
  }

  # ---- 生存：仅 TCGA 肿瘤 ----
  tum <- smp[type == "Tumor"]
  pid <- substr(tum, 1, 12)
  os_sub <- os[match(pid, os$ID), ]
  ok <- !is.na(os_sub$status) & !is.na(os_sub$time) & os_sub$time > 0
  sv <- rbindlist(lapply(rownames(mat), function(g) {
    x <- mat[g, tum]; keep <- ok & !is.na(x)
    if (sum(keep) < 20 || length(unique(x[keep])) < 2)
      return(data.table(gene = g, logrank_p = NA_real_, HR = NA_real_, n_tumor = sum(keep)))
    grp <- ifelse(x[keep] > median(x[keep]), "High", "Low")
    d <- data.frame(time = os_sub$time[keep], status = os_sub$status[keep],
                    grp = factor(grp, levels = c("Low", "High")))
    p <- pchisq(survdiff(Surv(time, status) ~ grp, data = d)$chisq, 1, lower.tail = FALSE)
    hr <- exp(coef(coxph(Surv(time, status) ~ grp, data = d)))[[1]]
    data.table(gene = g, logrank_p = p, HR = hr, n_tumor = sum(keep))
  }))
  m <- merge(de, sv, by = "gene", all.x = TRUE)
  m[, cancer := cn]
  res_list[[cn]] <- m
  message(sprintf("%s: tumor=%d normal=%d", cn, sum(type == "Tumor"), sum(type == "Normal")))
}

out <- rbindlist(res_list, fill = TRUE)
setcolorder(out, c("cancer","gene","logFC","p_diff","fdr_diff","logrank_p","HR","n_tumor"))
fwrite(out, file.path(outdir, "enzyme_pancancer_bind_stats.csv"))
cat("done. cancers:", length(unique(out$cancer)), " rows:", nrow(out), "\n")
