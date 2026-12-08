# =============================================================================
# 10a_fig2_features.R —— Fig 2B/2C：酶–底物互作的六维关联特征
# 用途：对文献报道的酶–底物对（Data S3/S4）、随机负样本与候选对，
#       计算 NMI（蛋白表达）、GO BP/CC/MF 语义相似、PPI 邻域相似、结构域对重现已。
# 输入：inputs/derived/DataS3.csv、DataS4.csv、substrates_110.csv
#       inputs/resources/HPA/ms_tissue.tsv（HPM 不可得，用 HPA 质谱组织蛋白组替代）
#       inputs/resources/STRING/9606.protein.links.v12.0.txt.gz
#       inputs/resources/Pfam/9606.tsv.gz
#       inputs/resources/KEGG/hsa05200.genes.tsv
# 输出：results/05_fig2/features_pairs.csv、candidate_pairs.csv、feature_summary.csv
# 依赖包：data.table、infotheo、GOSemSim、org.Hs.eg.db
# 关键口径：
#   NMI   —— 每个蛋白在 20 个组织中的强度，缺失记 0，按分位数离散成 3 档，
#            NMI(X,Y)=2I(X;Y)/(H(X)+H(Y))（与原文公式一致）；
#   GO    —— GOSemSim::geneSim(measure="Wang")；
#   PPI.NS—— STRING combined_score>=400 的邻居集，Fisher 精确检验，-log10(P)；
#   AS    —— Pfam 结构域对在文献对背景中的重现频率加权和 / 全部可能结构域对数。
# 与原文差异：HPM（需学术注册）→ HPA 质谱组织蛋白组；COSMIC 基因集（需登录）
#             → KEGG hsa05200 通路基因作候选池。
# =============================================================================

source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({
  library(infotheo); library(GOSemSim); library(org.Hs.eg.db); library(AnnotationDbi)
})
set.seed(42)
OUT <- file.path(RES, "05_fig2"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
FEA <- c("NMI","BP","CC","MF","PPI.NS","AS")
RESDIR <- file.path(INPUT, "resources")

# ---- 一、待计算的蛋白对 ----
s3 <- fread(file.path(INPUT, "derived", "DataS3.csv"))   # Acetyltransferase, substrate
s4 <- fread(file.path(INPUT, "derived", "DataS4.csv"))   # Deacetylase, substrate
setnames(s3, c("enzyme","substrate","pmid"))
setnames(s4, c("enzyme","substrate","pmid"))
pos <- rbind(data.table(enzyme = s3$enzyme, substrate = s3$substrate, type = "reported_AT"),
             data.table(enzyme = s4$enzyme, substrate = s4$substrate, type = "reported_KDAC"))
pos <- unique(pos[, .(enzyme, substrate)])

# 候选池：KEGG hsa05200 基因 + Data S8 的 110 个底物
kegg <- fread(file.path(RESDIR, "KEGG", "hsa05200.genes.tsv"), header = FALSE)
kegg_ids <- unique(gsub("^hsa:", "", kegg[[2]]))
kegg_sym <- tryCatch(AnnotationDbi::mapIds(org.Hs.eg.db, keys = kegg_ids,
                                           keytype = "ENTREZID", column = "SYMBOL",
                                           multiVals = "first"), error = function(e) character(0))
cand_pool <- unique(c(na.omit(kegg_sym), fread(file.path(INPUT, "derived", "substrates_110.csv"))$substrate))
cat("candidate pool:", length(cand_pool), "\n")

# 候选对：33 个酶 × 候选池（去掉已报道对）
cand <- CJ(enzyme = ENZYMES, substrate = cand_pool)
cand <- cand[!paste(enzyme, substrate) %in% paste(pos$enzyme, pos$substrate)]
cand <- unique(cand)
cat("candidate pairs:", nrow(cand), "\n")

# 负样本：从候选池随机取与正样本等量的对（不与正样本重叠）
neg <- unique(data.table(
  enzyme = sample(ENZYMES, nrow(pos) * 3, replace = TRUE),
  substrate = sample(cand_pool, nrow(pos) * 3, replace = TRUE)))
neg <- neg[!paste(enzyme, substrate) %in% paste(pos$enzyme, pos$substrate)]
neg <- unique(neg)[1:nrow(pos)]

pairs_all <- rbind(pos[, .(enzyme, substrate, label = 1, type = "reported")],
                   neg[, .(enzyme, substrate, label = 0, type = "random")])

# ---- 二、NMI（HPA 组织蛋白组）----
hpa <- fread(file.path(RESDIR, "HPA", "ms_tissue.tsv"))
hpa[, intensity := as.numeric(Intensity)]
hpa[is.na(intensity), intensity := 0]
# 同一基因同一组织多条记录取最大强度
hpa_agg <- hpa[, .(intensity = max(intensity)), by = .(gene = `Gene name`, Tissue)]
hpa_w <- dcast(hpa_agg, gene ~ Tissue, value.var = "intensity", fill = 0)
hpa_mat <- as.matrix(hpa_w[, -1]); rownames(hpa_mat) <- hpa_w$gene
# 按分位数离散为 3 档
disc <- t(apply(hpa_mat, 1, function(x) {
  q <- unique(quantile(x, c(1/3, 2/3), na.rm = TRUE))
  if (length(q) < 2) return(rep(1L, length(x)))       # 该组织几乎恒定，全部归为一档
  cut(x, breaks = unique(c(-Inf, q, Inf)), labels = FALSE)
}))
rownames(disc) <- rownames(hpa_mat)

nmi_pair <- function(a, b) {
  if (!a %in% rownames(disc) || !b %in% rownames(disc)) return(NA_real_)
  x <- disc[a, ]; y <- disc[b, ]
  mi <- infotheo::mutinformation(x, y)
  hx <- infotheo::entropy(x); hy <- infotheo::entropy(y)
  if ((hx + hy) == 0) return(0)
  2 * mi / (hx + hy)
}

# ---- 三、GO 语义相似 ----
gods <- list(
  # keytype 必须与后面传入的基因符号一致；默认是 ENTREZID，传 SYMBOL 会全部返回 NA
  BP = suppressWarnings(godata(org.Hs.eg.db, keytype = "SYMBOL", ont = "BP", computeIC = TRUE)),
  CC = suppressWarnings(godata(org.Hs.eg.db, keytype = "SYMBOL", ont = "CC", computeIC = TRUE)),
  MF = suppressWarnings(godata(org.Hs.eg.db, keytype = "SYMBOL", ont = "MF", computeIC = TRUE))
)
go_pair <- function(a, b, d) {
  v <- tryCatch(GOSemSim::geneSim(a, b, semData = d, measure = "Wang", combine = "BMA"),
                error = function(e) NA_real_)
  as.numeric(v[1])
}

# ---- 四、PPI.NS（STRING）----
str <- fread(file.path(RESDIR, "STRING", "9606.protein.links.v12.0.txt.gz"))
str <- str[combined_score >= 400]
info_file <- file.path(RESDIR, "STRING", "9606.protein.info.v12.0.txt.gz")
if (!file.exists(info_file)) stop("STRING official protein.info mapping required: ", info_file)
info <- fread(info_file, skip = 1, header = FALSE)
setnames(info, c("ensp", "symbol", "size", "annot"))
map <- unique(info[, .(ensp, symbol)])
str2 <- merge(str, map, by.x = "protein1", by.y = "ensp", all.x = FALSE)
str2 <- merge(str2, map, by.x = "protein2", by.y = "ensp", all.x = FALSE, suffixes = c("1","2"))
str2 <- str2[!is.na(symbol1) & !is.na(symbol2)]
nb <- split(c(str2$symbol2, str2$symbol1), c(str2$symbol1, str2$symbol2))
nb <- lapply(nb, unique)
universe <- length(unique(c(str2$symbol1, str2$symbol2)))

ppi_ns <- function(a, b) {
  na <- nb[[a]]; nbb <- nb[[b]]
  if (is.null(na) || is.null(nbb)) return(0)
  ov <- length(intersect(na, nbb))
  # Fisher: 两个邻居集的重叠是否显著多于随机
  m <- matrix(c(ov, length(na) - ov, length(nbb) - ov,
                universe - length(union(na, nbb))), nrow = 2, byrow = TRUE)
  p <- tryCatch(fisher.test(m, alternative = "greater")$p.value, error = function(e) 1)
  -log10(max(p, 1e-300))
}

# ---- 五、结构域对重现（AS）----
pf <- fread(file.path(RESDIR, "Pfam", "9606.tsv.gz"), skip = 3, header = FALSE)
setnames(pf, c("seqid","aln_start","aln_end","env_start","env_end","hmm_acc","hmm_name",
               "type","hmm_start","hmm_end","hmm_length","bit","eval","clan"))
doms <- split(unique(pf[, .(seqid, hmm_acc)])$hmm_acc, unique(pf[, .(seqid, hmm_acc)])$seqid)
# UniProt AC → 基因符号
ac <- names(doms)
acsym <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = ac, keytype = "UNIPROT",
                               column = "SYMBOL", multiVals = "first")
doms_sym <- doms[!is.na(acsym)]
names(doms_sym) <- unname(acsym[!is.na(acsym)])
# 背景：文献报道对中的结构域对频率
bg_dp <- rbindlist(lapply(seq_len(nrow(pos)), function(i) {
  a <- doms_sym[[pos$enzyme[i]]]; b <- doms_sym[[pos$substrate[i]]]
  if (is.null(a) || is.null(b)) return(NULL)
  CJ(dp = paste(rep(a, each = length(b)), rep(b, times = length(a)), sep = "|"))
}))
bg_freq <- bg_dp[, .N, by = dp]
bg_freq[, w := N / sum(N)]

as_pair <- function(a, b) {
  if (is.na(a) || is.na(b)) return(NA_real_)
  da <- if (a %in% names(doms_sym)) doms_sym[[a]] else NULL
  db <- if (b %in% names(doms_sym)) doms_sym[[b]] else NULL
  if (is.null(da) || is.null(db) || length(da) == 0 || length(db) == 0) return(0)
  dp <- paste(rep(da, each = length(db)), rep(db, times = length(da)), sep = "|")
  # Exclude this benchmark pair from the label-derived domain background.
  # AS remains descriptive; audited SVM excludes AS entirely because held-out
  # positives must also be excluded from the background for every CV split.
  local_freq <- copy(bg_freq)
  if (any(pos$enzyme == a & pos$substrate == b)) {
    own <- table(dp)
    own_count <- as.integer(own[match(local_freq$dp, names(own))])
    own_count[is.na(own_count)] <- 0L
    local_freq[, N := pmax(0L, N - own_count)]
    local_freq[, w := N / max(sum(N), 1)]
  }
  ws <- local_freq$w[match(dp, local_freq$dp)]
  sum(ws, na.rm = TRUE) / length(dp)
}

# ---- 六、批量计算 ----
feat <- function(dt) {
  dt[, `:=`(
    NMI = mapply(function(a, b) tryCatch(nmi_pair(a, b), error = function(e) NA_real_),
                 enzyme, substrate),
    BP  = mapply(go_pair, enzyme, substrate, MoreArgs = list(d = gods$BP)),
    CC  = mapply(go_pair, enzyme, substrate, MoreArgs = list(d = gods$CC)),
    MF  = mapply(go_pair, enzyme, substrate, MoreArgs = list(d = gods$MF)),
    PPI.NS = mapply(ppi_ns, enzyme, substrate),
    AS = mapply(function(a, b) tryCatch(as_pair(a, b), error = function(e) NA_real_),
                enzyme, substrate)
  )]
  dt
}
cat("computing features for", nrow(pairs_all), "reported/random pairs...\n")
fp <- feat(copy(pairs_all))
fwrite(fp, file.path(OUT, "features_pairs.csv"))

# 候选对特征（分批，避免内存与时间爆炸）
cat("computing features for", nrow(cand), "candidate pairs...\n")
cand_feat <- feat(copy(cand))
# Preserve missing annotation features. Fit imputation inside each training fold
# in asi_validation.py; do not fill using the complete labeled benchmark here.
fwrite(cand_feat, file.path(OUT, "candidate_features_raw.csv"))

# 摘要
summ <- rbind(
  fp[label == 1, lapply(.SD, function(x) median(x, na.rm = TRUE)),
     .SDcols = c("NMI","BP","CC","MF","PPI.NS","AS")][, grp := "reported"],
  fp[label == 0, lapply(.SD, function(x) median(x, na.rm = TRUE)),
     .SDcols = c("NMI","BP","CC","MF","PPI.NS","AS")][, grp := "random"]
)
fwrite(summ, file.path(OUT, "feature_summary.csv"))
print(summ)
cat("10a done\n")
