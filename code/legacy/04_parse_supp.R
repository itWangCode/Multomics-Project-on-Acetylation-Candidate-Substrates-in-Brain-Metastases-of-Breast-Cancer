# =============================================================================
# 04_parse_supp.R —— 解析补充数据 Data S1–S13 为统一 CSV
# 用途：把 Springer 的 .xls 补充表（首行为标题）整理成可直接读取的 CSV。
# 输入：inputs/article_supp/supp_data/MOESM*.xls
# 输出：inputs/derived/DataS*.csv
# 依赖包：readxl / data.table
# =============================================================================
source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({ library(readxl) })

sup <- file.path(INPUT, "article_supp", "supp_data")
out <- file.path(INPUT, "derived"); dir.create(out, showWarnings = FALSE, recursive = TRUE)

map <- c(S1="MOESM2.xls", S2="MOESM3.xls", S3="MOESM4.xls", S4="MOESM5.xls",
         S5="MOESM6.xls", S6="MOESM7.xls", S7="MOESM8.xls", S8="MOESM9.xls",
         S9="MOESM10.xls", S10="MOESM11.xls", S11="MOESM12.xls",
         S12="MOESM13.xls", S13="MOESM14.xls")

for (k in names(map)) {
  f <- file.path(sup, map[[k]])
  if (!file.exists(f)) { message("missing ", f); next }
  x <- read_excel(f, sheet = 1, skip = 1)   # 首行是表标题
  names(x) <- make.names(names(x))
  fwrite(as.data.table(x), file.path(out, paste0("Data", k, ".csv")))
  cat(k, nrow(x), "rows", ncol(x), "cols\n")
}

# 110 个候选底物（Data S8 中 Substrate 唯一值）
s8 <- fread(file.path(out, "DataS8.csv"))
cat("S8 pairs:", nrow(s8), " unique substrates:", uniqueN(s8$Substrate),
    " unique enzymes:", uniqueN(s8$Enzyme), "\n")
fwrite(data.table(substrate = sort(unique(s8$Substrate))),
       file.path(out, "substrates_110.csv"))
