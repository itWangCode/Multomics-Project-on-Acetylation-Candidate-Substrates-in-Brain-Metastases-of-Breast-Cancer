# =============================================================================
# 07d_fig4_clinical.R —— Fig 4H–4J：AIScore 与临床特征的卡方检验环形图
# 用途：把三个队列按 AIScore 中位数分高低组，比较年龄、性别、分期与生存结局
#       的构成差异，用环形图呈现并标注卡方 P。
# 输入：results/04_AIScore/riskscore.csv
#       data/processed/coad_TCGA.qs2（含 clin）
#       data/bulk/coad/raw/GSE29621、GSE17536 的 series matrix（重新解析临床字段）
# 输出：results/04_AIScore/fig4H_J_rings.pdf/png、clinical_chisq.csv
# 依赖包：data.table、ggplot2、patchwork
# 关键口径：年龄以 65 岁分组；分期 I/II 与 III/IV；结局按 OS 事件（dead vs alive）。
# =============================================================================

source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({ library(qs2); library(patchwork) })

OUT <- file.path(RES, "04_AIScore")
rs <- fread(file.path(OUT, "riskscore.csv"))

# ---- 一、临床字段 ----
get_meta <- function(meta, key) {
  ln <- grep(paste0("^!Sample_characteristics_ch1\t.*", key), meta, value = TRUE, ignore.case = TRUE)
  if (!length(ln)) return(NULL)
  gsub('"', '', sub("^[^:]+:[ ]*", "", strsplit(ln[1], "\t")[[1]][-1]))
}
read_meta <- function(gse) {
  f <- file.path(DATA, "raw", gse, paste0(gse, "_series_matrix.txt.gz"))
  readLines(gzfile(f))[grepl("^!", readLines(gzfile(f)))]
}

tcga_clin <- qs_read(file.path(DATA, "processed", "coad_TCGA.qs2"))$clin

# GSE29621
m1 <- read_meta("GSE29621")
c1 <- data.table(sample = rs[cohort == "GSE29621", sample],
                 age = NA, gender = get_meta(m1, "gender"),
                 stage = get_meta(m1, "ajcc staging"),
                 event = get_meta(m1, "os event"))
# GSE17536
m2 <- read_meta("GSE17536")
c2 <- data.table(sample = rs[cohort == "GSE17536", sample],
                 age = get_meta(m2, "age"), gender = get_meta(m2, "gender"),
                 stage = get_meta(m2, "ajcc_stage"),
                 event = get_meta(m2, "overall_event"))

c0 <- data.table(sample = rs[cohort == "TCGA-COAD", sample],
                 age = tcga_clin$age, gender = tcga_clin$gender,
                 stage = tcga_clin$stage,
                 event = ifelse(rs[cohort == "TCGA-COAD", status] == 1, "dead", "alive"))
clin <- rbindlist(list(c0[, cohort := "TCGA-COAD"],
                       c1[, cohort := "GSE29621"],
                       c2[, cohort := "GSE17536"]), fill = TRUE)

# 归一化字段
clin[, age_grp := ifelse(is.na(age), NA, ifelse(as.numeric(age) > 65, "> 65 years", "<= 65 years"))]
clin[, sex := ifelse(is.na(gender), NA, ifelse(grepl("^m", gender, ignore.case = TRUE), "Male", "Female"))]
clin[, stage_grp := ifelse(is.na(stage), NA,
                           ifelse(grepl("IV|4", stage), "Stage III/IV",
                                  ifelse(grepl("III|3", stage), "Stage III/IV", "Stage I/II")))]
clin[, os_event := ifelse(is.na(event), NA,
                          ifelse(grepl("dead|death", event, ignore.case = TRUE), "Dead", "Alive"))]

clin <- merge(clin, rs[, .(sample, cohort, RS)], by = c("sample","cohort"))
clin[, AIScore := ifelse(RS > median(RS, na.rm = TRUE), "High", "Low"), by = cohort]

# ---- 二、卡方检验 ----
vars <- c(age_grp = "Age", sex = "Gender", stage_grp = "Stage", os_event = "OS event")
chisq_rows <- list()
for (cn in unique(clin$cohort)) {
  for (v in names(vars)) {
    d <- clin[cohort == cn & !is.na(get(v))]
    if (nrow(d) < 10) next
    tab <- table(d$AIScore, d[[v]])
    if (ncol(tab) < 2) next
    p <- tryCatch(suppressWarnings(chisq.test(tab)$p.value), error = function(e) NA)
    chisq_rows[[length(chisq_rows) + 1]] <- data.table(cohort = cn, variable = vars[[v]], p = p)
  }
}
chisq <- rbindlist(chisq_rows)
fwrite(chisq, file.path(OUT, "clinical_chisq.csv"))

# ---- 三、环形图 ----
ring_plot <- function(cn, v, title) {
  d <- clin[cohort == cn & !is.na(get(v))]
  if (nrow(d) < 5) return(NULL)
  cnt <- d[, .N, by = .(AIScore, cat = get(v))]
  cnt[, frac := N / sum(N), by = AIScore]
  pv <- chisq[cohort == cn & variable == title, p]
  ggplot(cnt, aes(x = 2, y = frac, fill = cat)) +
    geom_col(width = 1, colour = "white") +
    coord_polar(theta = "y") + xlim(0.5, 2.5) +
    facet_wrap(~ AIScore, nrow = 1) +
    labs(title = title, subtitle = sprintf("chi-square p = %.3f", pv)) +
    theme_void(base_size = 8) +
    theme(legend.title = element_blank(), legend.position = "right",
          plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 7))
}

plot_cohort <- function(cn) {
  ps <- lapply(names(vars), function(v) ring_plot(cn, v, vars[[v]]))
  ps <- ps[!sapply(ps, is.null)]
  if (!length(ps)) return(NULL)
  wrap_plots(ps, nrow = 1) + plot_annotation(title = cn)
}
plots <- lapply(c("TCGA-COAD","GSE29621","GSE17536"), plot_cohort)
plots <- plots[!sapply(plots, is.null)]
p <- wrap_plots(plots, ncol = 1)
save_fig(p, "fig4H_J_rings", w = 10, h = 9, dir = OUT)
cat("Fig4H-J done\n")
