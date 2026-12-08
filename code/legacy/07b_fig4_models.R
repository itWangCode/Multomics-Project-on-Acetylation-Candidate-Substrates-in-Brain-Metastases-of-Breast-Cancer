# =============================================================================
# 07b_fig4_models.R —— Fig 4B/4C：101 类机器学习组合构建 AIScore
# 用途：在 TCGA-COAD 训练集上，用 10 种生存建模方法及其两两串联组合
#       （共 10 单模型 + 100 双模型）拟合风险评分，并在 GSE29621/GSE17536
#       外部验证；逐模型逐队列计算 C-index，供 Fig 4B 热图使用。
# 输入：data/processed/coad_TCGA.qs2、coad_GSE29621.qs2、coad_GSE17536.qs2
#       results/04_AIScore/candidate_genes.csv（单因素 P<0.05）
# 输出：results/04_AIScore/model_cache/*.qs2（逐模型风险评分，可续跑）
#       results/04_AIScore/cindex_all_models.csv
# 依赖包：Mime1、qs2
# 关键参数：unicox.filter.for.candi=TRUE、P<0.05、StepCox 方向 both、
#           RSF nodesize=5、seed=42、8 核。
# 与原文差异：原文称 101 个组合；本脚本按「10 单 + 10×10 双」执行，
#             实际成功数记录在 cindex 表中，不硬凑 101。
# =============================================================================

# This historical runner selected/reported models using external-cohort scores
# and provided no nested training-only assessment. Do not reuse those estimates.
stop("Unsafe legacy model search disabled. Run audit_bulk/run_coad_validation.R for audited nested training-only validation.")
source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({ library(qs2) })
suppressPackageStartupMessages(library(Mime1))
set.seed(42)

OUT <- file.path(RES, "04_AIScore")
CACHE <- file.path(OUT, "model_cache"); dir.create(CACHE, showWarnings = FALSE, recursive = TRUE)

# ---- 一、组装队列数据 ----
mk_df <- function(qs, genes) {
  o <- qs_read(qs)
  e <- t(o$expr[intersect(genes, rownames(o$expr)), , drop = FALSE])
  # 跨平台尺度对齐：GEO 微阵列 log2 强度与 TCGA log2(TPM+1) 动态范围不同，
  # 直接代入会让风险分在验证集上退化为近似常数；按队列内基因 z-score 后再建模。
  e <- scale(e)
  # Mime1 要求每个队列前三列依次为 ID、OS.time、OS
  d <- data.frame(ID = o$surv$sample, OS.time = o$surv$time, OS = o$surv$status,
                  as.data.frame(e), check.names = FALSE)
  d <- d[!is.na(d$OS.time) & d$OS.time > 0 & !is.na(d$OS), ]
  rownames(d) <- NULL
  d
}

cand <- fread(file.path(OUT, "candidate_genes.csv"))$gene
tr <- mk_df(file.path(DATA, "processed", "coad_TCGA.qs2"), cand)
v1 <- mk_df(file.path(DATA, "processed", "coad_GSE29621.qs2"), cand)
v2 <- mk_df(file.path(DATA, "processed", "coad_GSE17536.qs2"), cand)

list_data <- list(train = tr, vali1 = v1, vali2 = v2)
saveRDS(list_data, file.path(OUT, "model_input.rds"))
cat("train:", nrow(tr), " vali1:", nrow(v1), " vali2:", nrow(v2),
    " genes:", ncol(tr) - 2, "\n")

MLS <- c("RSF","Enet","StepCox","CoxBoost","plsRcox","superpc",
         "GBM","survivalsvm","Ridge","Lasso")

run_one <- function(m1, m2 = NULL) {
  key <- if (is.null(m2)) paste0("single_", m1) else
    paste0("double_", gsub("[^A-Za-z0-9]", "", m1), "_", gsub("[^A-Za-z0-9]", "", m2))
  f <- file.path(CACHE, paste0(key, ".qs2"))
  if (file.exists(f)) return(qs_read(f))
  set.seed(42)
  r <- try(if (is.null(m2)) {
    ML.Dev.Prog.Sig(train_data = tr, list_train_vali_Data = list_data,
                    candidate_genes = cand, unicox.filter.for.candi = TRUE,
                    unicox_p_cutoff = 0.05, mode = "single", single_ml = m1,
                    direction_for_stepcox = "both", nodesize = 5, seed = 42,
                    cores_for_parallel = 8)
  } else {
    ML.Dev.Prog.Sig(train_data = tr, list_train_vali_Data = list_data,
                    candidate_genes = cand, unicox.filter.for.candi = TRUE,
                    unicox_p_cutoff = 0.05, mode = "double", double_ml1 = m1,
                    double_ml2 = m2, direction_for_stepcox = "both", nodesize = 5,
                    seed = 42, cores_for_parallel = 8)
  }, silent = TRUE)
  if (inherits(r, "try-error")) {
    cat("FAIL", key, ":", as.character(r), "\n"); return(NULL)
  }
  qs_save(r$riskscore, f, nthreads = 4)
  cat("done", key, "\n")
  r$riskscore
}

all_rs <- list()
for (m in MLS) { x <- run_one(m); if (!is.null(x)) all_rs <- c(all_rs, x) }  # x 已按模型名命名
for (m1 in MLS) for (m2 in MLS) {
  x <- run_one(m1, m2); if (!is.null(x)) all_rs <- c(all_rs, x)
}

ml <- list(riskscore = all_rs)
qs_save(ml, file.path(OUT, "ml_res.qs2"), nthreads = 4)
cat("models succeeded:", length(all_rs), "\n")
