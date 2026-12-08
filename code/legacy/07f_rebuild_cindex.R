# =============================================================================
# 07f_rebuild_cindex.R —— 从 101 个模型缓存重建 C-index 表
# 用途：07b 里 `c(all_rs, x)` 在 x 为“按队列命名的 riskscore”时会发生名字覆盖，
#       导致最终 ml_res 只剩 34 个模型。这里直接读 model_cache/ 下 101 个文件，
#       按文件名还原模型名，重算三队列 C-index，供 Fig 4B 使用。
# 输入：results/04_AIScore/model_cache/*.qs2、logs/07b_models.log（失败模型）
# 输出：results/04_AIScore/cindex_all_models.csv（覆盖）、ml_res_fixed.qs2
# 依赖包：qs2、survival、data.table
# 口径：C-index = summary(coxph(Surv ~ RS))$concordance[1]（与 Mime 内部一致）。
# =============================================================================

source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({ library(qs2); library(survival) })

OUT <- file.path(RES, "04_AIScore")
CACHE <- file.path(OUT, "model_cache")

pretty <- function(x) {
  x <- sub("^StepCox$", "StepCox[both]", x)
  x <- sub("^Enet$", "Enet[α=0.1]", x)
  x <- sub("^survivalsvm$", "survival - SVM", x)
  x <- sub("^superpc$", "SuperPC", x)
  x
}

cidx <- function(df) {
  d <- df[is.finite(df$RS) & is.finite(df$OS.time) & df$OS.time > 0, ]
  if (nrow(d) < 20 || length(unique(d$OS)) < 2) return(NA_real_)
  cc <- try(survival::concordance(Surv(OS.time, OS) ~ RS,
                                  data = d, reverse = TRUE), silent = TRUE)
  if (inherits(cc, "try-error")) return(NA_real_)
  as.numeric(cc$concordance)
}

files <- list.files(CACHE, pattern = "[.]qs2$")
rows <- list(); models <- list()
for (f in files) {
  key <- sub("[.]qs2$", "", f)
  if (startsWith(key, "single_")) {
    nm <- pretty(sub("^single_", "", key))
  } else {
    k <- sub("^double_", "", key)
    parts <- strsplit(k, "_")[[1]]
    # 名字形如 M1_M2；M1/M2 本身不含下划线，直接前两段
    nm <- paste(pretty(parts[1]), "+", pretty(parts[2]))
  }
  r <- try(qs_read(file.path(CACHE, f)), silent = TRUE)
  if (inherits(r, "try-error")) next
  # 缓存里存的是 list("<模型名>" = list(train/vali1/vali2))，取第一层
  if (!is.null(names(r)) && all(c("train","vali1","vali2") %in% names(r[[1]]))) r <- r[[1]]
  models[[nm]] <- r
  rows[[length(rows) + 1]] <- data.table(
    model = nm, TCGA = cidx(r$train), GSE29621 = cidx(r$vali1),
    GSE17536 = cidx(r$vali2))
}
ci <- rbindlist(rows)
ci[, mean_c := rowMeans(.SD, na.rm = TRUE), .SDcols = c("TCGA","GSE29621","GSE17536")]
ci[, model_selection_eligible := FALSE]
# This legacy table is descriptive only; select using nested training-only CV.
setorder(ci, model)
fwrite(ci, file.path(OUT, "cindex_all_models.csv"))
qs_save(list(riskscore = models), file.path(OUT, "ml_res_fixed.qs2"), nthreads = 4)
cat("models rebuilt:", nrow(ci), "\n")
print(head(ci, 6))
