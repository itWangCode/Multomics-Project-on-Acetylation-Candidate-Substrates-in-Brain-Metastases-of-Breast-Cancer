# =============================================================================
# 06_prepare_coad.R —— 准备 TCGA-COAD 与两个 GEO 验证队列，供 AIScore 建模
# 用途：把 110 个候选底物的表达（log2 尺度）与 OS/DFS 临床表整理成统一对象，
#       供 Fig 4 的单因素 Cox、101 组合建模与生存曲线使用。
# 输入：<PANCAN>/TCGAdata_TPM/TCGA-COAD_TPM.txt、OS.txt、MSI.txt
#       data/bulk/coad/raw/GSE29621/*_series_matrix.txt.gz、data/bulk/coad/raw/GSE17536/*
#       inputs/derived/substrates_110.csv
# 输出：data/processed/coad_<cohort>.qs2（list: expr / surv / clin）
#       results/04_AIScore/cohort_summary.csv
# 依赖包：data.table、qs2、hgu133plus2.db、AnnotationDbi、TCGAbiolinks
# 关键口径：探针→基因符号取同一基因多探针的中位表达；log2 判定见脚本内注释；
#           生存时间统一为月；GEO 队列不做跨队列批次校正（原文口径）。
# =============================================================================

source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({
  library(qs2); library(hgu133plus2.db); library(AnnotationDbi)
})

out <- file.path(DATA, "processed"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
resdir <- file.path(RES, "04_AIScore"); dir.create(resdir, showWarnings = FALSE, recursive = TRUE)
subs <- fread(file.path(INPUT, "derived", "substrates_110.csv"))$substrate

# ---- 一、TCGA-COAD ----
dt <- read_tcga_tpm("COAD", genes = subs)
type <- attr(dt, "sample_type")
tum <- sort(names(type)[type == "Tumor" & substr(names(type), 14, 15) == "01"])
tum <- tum[!duplicated(substr(tum, 1, 12))]
expr <- log2(as.matrix(dt[, tum, drop = FALSE]) + 1); rownames(expr) <- dt$gene
expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]

os <- read_surv("OS"); os$ID <- substr(os$ID, 1, 12)
pid <- substr(tum, 1, 12)
m <- match(pid, os$ID)
surv <- data.frame(sample = tum, time = os$time[m], status = os$status[m])
surv <- surv[!is.na(surv$time) & !is.na(surv$status) & surv$time > 0, ]
# 表达矩阵同步裁到有生存信息的样本，保证 expr 列与 surv 行一一对应
expr <- expr[, surv$sample, drop = FALSE]

msi <- fread(file.path(PANCAN, "MSI.txt"))
clin <- data.frame(sample = surv$sample,
                   MSI = msi$MSI[match(substr(surv$sample, 1, 16), msi$id)])

# GDC 临床（年龄/性别/分期）
gdc <- tryCatch({
  x <- TCGAbiolinks::GDCquery_clinic("TCGA-COAD", "clinical")
  data.frame(patient = substr(x$submitter_id, 1, 12),
             age = x$age_at_index, gender = x$gender,
             stage = x$ajcc_pathologic_stage,
             grade = if ("tumor_grade" %in% names(x)) x$tumor_grade else NA)
}, error = function(e) NULL)
if (!is.null(gdc)) {
  clin$age <- gdc$age[match(substr(clin$sample, 1, 12), gdc$patient)]
  clin$gender <- gdc$gender[match(substr(clin$sample, 1, 12), gdc$patient)]
  clin$stage <- gdc$stage[match(substr(clin$sample, 1, 12), gdc$patient)]
}

qs_save(list(expr = expr, surv = surv, clin = clin),
        file.path(out, "coad_TCGA.qs2"), nthreads = 4)

# ---- 二、GEO 验证队列 ----
# 读取 series matrix：跳过 ! 开头的元数据行，第一行为探针 ID + 样本
read_series <- function(gse) {
  f <- file.path(DATA, "raw", gse, paste0(gse, "_series_matrix.txt.gz"))
  ln <- readLines(gzfile(f))
  meta <- ln[grepl("^!", ln)]
  tab  <- ln[!grepl("^!", ln) & nzchar(ln)]
  dt <- fread(text = paste(tab, collapse = "\n"), header = TRUE, data.table = FALSE)
  names(dt)[1] <- "ID_REF"
  list(dt = dt, meta = meta)
}
get_meta <- function(meta, key) {
  ln <- grep(paste0("^!Sample_characteristics_ch1\t.*", key), meta, value = TRUE,
             ignore.case = TRUE)
  if (!length(ln)) return(NULL)
  v <- strsplit(ln[1], "\t")[[1]][-1]
  gsub('"', '', sub("^[^:]+:\\s*", "", v))
}

prep_geo <- function(gse) {
  s <- read_series(gse)
  dt <- s$dt
  # 探针 → 基因符号（hgu133plus2），同基因多探针取中位表达
  sym <- mapIds(hgu133plus2.db, keys = dt$ID_REF, keytype = "PROBEID",
                column = "SYMBOL", multiVals = "first")
  keep <- !is.na(sym) & sym %in% subs
  m <- as.matrix(dt[keep, -1, drop = FALSE]); rownames(m) <- sym[keep]
  m <- apply(m, 2, as.numeric); rownames(m) <- sym[keep]
  # log2 判定：最大值 > 50 视为未 log（GPL570 MAS5 线性尺度常见）
  if (max(m, na.rm = TRUE) > 50) m <- log2(m + 1)
  # 多探针取中位
  m <- do.call(rbind, lapply(split(seq_len(nrow(m)), rownames(m)), function(ix)
    matrix(apply(m[ix, , drop = FALSE], 2, median, na.rm = TRUE), nrow = 1,
           dimnames = list(rownames(m)[ix[1]], colnames(m)))))
  list(m = m, meta = s$meta, n = ncol(m))
}

# GSE29621：OS 单位已是月；事件 alive/dead
s1 <- prep_geo("GSE29621")
os1_time <- as.numeric(get_meta(s1$meta, "overall survival"))
ev1 <- tolower(get_meta(s1$meta, "os event"))
os1_ev <- ifelse(ev1 == "dead", 1, ifelse(ev1 == "alive", 0, NA_integer_))
surv1 <- data.frame(sample = colnames(s1$m), time = os1_time, status = os1_ev)

# GSE17536：OS / DFS 均为月
s2 <- prep_geo("GSE17536")
os2_time <- as.numeric(get_meta(s2$meta, "overall survival follow-up time"))
ev2 <- tolower(get_meta(s2$meta, "overall_event"))
os2_ev <- ifelse(ev2 == "death", 1, ifelse(ev2 %in% c("alive", "no death", "censored", "no event"), 0, NA_integer_))
dfs2_time<- as.numeric(get_meta(s2$meta, "dfs_time"))
dfs_ev <- tolower(get_meta(s2$meta, "dfs_event"))
dfs2_ev <- ifelse(dfs_ev == "recurrence", 1, ifelse(dfs_ev %in% c("no recurrence", "censored", "no event"), 0, NA_integer_))
surv2 <- data.frame(sample = colnames(s2$m), time = os2_time, status = os2_ev,
                    dfs_time = dfs2_time, dfs_status = dfs2_ev)

qs_save(list(expr = s1$m, surv = surv1), file.path(out, "coad_GSE29621.qs2"), nthreads = 4)
qs_save(list(expr = s2$m, surv = surv2), file.path(out, "coad_GSE17536.qs2"), nthreads = 4)

summ <- data.frame(
  cohort = c("TCGA-COAD","GSE29621","GSE17536"),
  samples = c(ncol(expr), ncol(s1$m), ncol(s2$m)),
  genes_covered = c(sum(subs %in% rownames(expr)), sum(subs %in% rownames(s1$m)),
                    sum(subs %in% rownames(s2$m))),
  events_OS = c(sum(surv$status), sum(surv1$status), sum(surv2$status))
)
fwrite(summ, file.path(resdir, "cohort_summary.csv"))
print(summ)
cat("prepare done\n")
