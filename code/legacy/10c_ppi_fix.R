# =============================================================================
# 10c_ppi_fix.R —— 重算 PPI.NS（用 STRING protein.info 的基因名映射）
# 用途：首版用 org.Hs.eg.db 的 ENSEMBLPROT 映射 STRING 蛋白 ID，仅 4,569 个能
#       对上，导致邻域重叠恒为 0；改用 STRING 官方 protein.info 的 preferred_name。
# 输入：inputs/resources/STRING/9606.protein.links.v12.0.txt.gz
#       inputs/resources/STRING/9606.protein.info.v12.0.txt.gz
#       results/05_fig2/features_pairs.csv、candidate_features_raw.csv
# 输出：同路径覆盖写 PPI.NS 列
# 依赖包：data.table
# 关键口径：combined_score>=400；邻居集重叠用单侧 Fisher 精确检验，PPI.NS=-log10(P)。
# =============================================================================

source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
OUT <- file.path(RES, "05_fig2")

info <- fread(file.path(INPUT, "resources", "STRING", "9606.protein.info.v12.0.txt.gz"),
              skip = 1, header = FALSE)
setnames(info, c("ensp", "symbol", "size", "annot"))
info <- info[, .(ensp, symbol)]

str <- fread(file.path(INPUT, "resources", "STRING", "9606.protein.links.v12.0.txt.gz"))
str <- str[combined_score >= 400]
str <- merge(str, info, by.x = "protein1", by.y = "ensp")
str <- merge(str, info, by.x = "protein2", by.y = "ensp", suffixes = c("1", "2"))
str <- str[symbol1 != "" & symbol2 != ""]
nb <- split(c(str$symbol2, str$symbol1), c(str$symbol1, str$symbol2))
nb <- lapply(nb, unique)
universe <- uniqueN(c(str$symbol1, str$symbol2))
cat("mapped proteins:", length(nb), " universe:", universe, "\n")

ppi_ns <- function(a, b) {
  na <- nb[[a]]; nbb <- nb[[b]]
  if (is.null(na) || is.null(nbb)) return(0)
  ov <- length(intersect(na, nbb))
  m <- matrix(c(ov, length(na) - ov, length(nbb) - ov,
                universe - length(union(na, nbb))), nrow = 2, byrow = TRUE)
  p <- tryCatch(fisher.test(m, alternative = "greater")$p.value, error = function(e) 1)
  -log10(max(p, 1e-300))
}

for (f in c("features_pairs.csv", "candidate_features_raw.csv")) {
  d <- fread(file.path(OUT, f))
  d[, PPI.NS := mapply(function(a, b) tryCatch(ppi_ns(a, b), error = function(e) 0),
                       enzyme, substrate)]
  fwrite(d, file.path(OUT, f))
  cat(f, "PPI.NS summary:\n"); print(summary(d$PPI.NS))
}
cat("done\n")
