# =============================================================================
# 09_fig1EF_cptac.R —— Fig 1E/1F：CPTAC 蛋白组层面的验证
# 用途：1E 比较 33 个酶的 mRNA–蛋白 Spearman 相关与随机蛋白对分布（BRCA）；
#       1F 比较各 CPTAC 队列肿瘤 vs 正常组织的蛋白差异（log2FC + P），
#       并用星号标注 mRNA 与蛋白方向是否一致。
# 输入：data/CPTAC/<COHORT>_proteome.cct、<COHORT>_rna.cct
#       results/01_pancancer/enzyme_pancancer_bind_stats.csv（mRNA 方向）
# 输出：results/02_fig1/fig1E_mrna_protein.*、fig1F_protein_tn.*、
#       fig1E_correlations.csv、fig1F_protein_stats.csv
# 依赖包：data.table、limma、ggplot2
# 关键口径：蛋白矩阵已是 log2 ratio（HNSC/PAAD 为 log2 intensity，见 README）；
#           随机对 = 随机抽取与酶同数量的基因对（1000 次）计算 Spearman r。
# =============================================================================

source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({ library(limma) })
set.seed(42)

outdir <- file.path(RES, "02_fig1"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
cp <- file.path(PROJ, "data", "proteomics", "CPTAC")

read_cptac <- function(f) {
  d <- fread(file.path(cp, f), data.table = FALSE)
  names(d)[1] <- "gene"
  d <- d[!duplicated(d$gene) & d$gene != "", ]
  mat <- as.matrix(d[, -1]); rownames(mat) <- d$gene
  mat
}

# ---- 一、Fig 1E：BRCA mRNA vs protein ----
prot <- read_cptac("BRCA_proteome.cct")
rna  <- read_cptac("BRCA_rna.cct")
common_samples <- intersect(colnames(prot), colnames(rna))
# 样本 ID 可能带 ||Normal 后缀，统一去掉后匹配
strip <- function(x) sub("\\|\\|.*$", "", x)
colnames(prot) <- strip(colnames(prot)); colnames(rna) <- strip(colnames(rna))
common_samples <- intersect(colnames(prot), colnames(rna))
cat("BRCA matched samples:", length(common_samples), "\n")

genes_common <- intersect(rownames(prot), rownames(rna))
enz <- intersect(ENZYMES, genes_common)

cor_one <- function(g) {
  x <- as.numeric(prot[g, common_samples]); y <- as.numeric(rna[g, common_samples])
  if (sum(is.finite(x) & is.finite(y)) < 10) return(NA_real_)
  cor(x, y, method = "spearman", use = "complete.obs")
}
r_enz <- sapply(enz, cor_one)
# 随机蛋白对：随机抽 33 个基因的 mRNA 与另一随机 33 个基因的蛋白配对
rand_r <- replicate(1000, {
  g1 <- sample(genes_common, 1); g2 <- sample(genes_common, 1)
  x <- as.numeric(prot[g1, common_samples]); y <- as.numeric(rna[g2, common_samples])
  if (sum(is.finite(x) & is.finite(y)) < 10) return(NA_real_)
  cor(x, y, method = "spearman", use = "complete.obs")
})
dens <- rbind(
  data.table(r = rand_r, group = "Random"),
  data.table(r = unname(r_enz), group = "Acetylase/Deacetylase")
)
dens <- dens[is.finite(r)]
fwrite(data.table(gene = names(r_enz), r = unname(r_enz)),
       file.path(outdir, "fig1E_correlations.csv"))

pE <- ggplot(dens, aes(x = r, fill = group, colour = group)) +
  geom_density(alpha = 0.45, linewidth = 0.5) +
  scale_fill_manual(values = c("Random" = "#F5A08C", "Acetylase/Deacetylase" = "#7FC8AE"), name = "From") +
  scale_colour_manual(values = c("Random" = "#E8755E", "Acetylase/Deacetylase" = "#3E9E7F"), name = "From") +
  labs(x = "R", y = "Density") + theme_pub(9)
save_fig(pE, "fig1E_mrna_protein", w = 4.2, h = 3.6, dir = outdir)

# ---- 二、Fig 1F：各癌种蛋白 T vs N ----
mrna_dir <- fread(file.path(RES, "01_pancancer", "enzyme_pancancer_bind_stats.csv"))
mrna_dir[, dir_mrna := sign(logFC)]

cohorts <- c("COAD","KIRC","LUAD","LUSC","HNSC","OV","PAAD","UCEC","BRCA","GBM")
f_map <- c(COAD="COAD", KIRC="KIRC", LUAD="LUAD", LUSC="LUSC", HNSC="HNSC",
           OV="OV", PAAD="PAAD", UCEC="UCEC", BRCA="BRCA", GBM="GBM")

st <- rbindlist(lapply(cohorts, function(cn) {
  f <- file.path(cp, paste0(cn, "_proteome.cct"))
  if (!file.exists(f)) return(NULL)
  m <- read_cptac(paste0(cn, "_proteome.cct"))
  grp <- ifelse(grepl("Normal", colnames(m)), "Normal",
                ifelse(grepl("Tumor", colnames(m)), "Tumor", NA))
  if (sum(grp == "Normal", na.rm = TRUE) < 3 || sum(grp == "Tumor", na.rm = TRUE) < 3)
    return(data.table(cohort = cn, gene = intersect(ENZYMES, rownames(m)),
                      logFC = NA_real_, p = NA_real_))
  m <- m[intersect(ENZYMES, rownames(m)), , drop = FALSE]
  ok <- !is.na(grp)
  d <- factor(grp[ok], levels = c("Normal","Tumor"))
  fit <- eBayes(lmFit(m[, ok, drop = FALSE], model.matrix(~ d)))
  tt <- topTable(fit, coef = "dTumor", number = Inf, sort.by = "none")
  data.table(cohort = cn, gene = rownames(tt), logFC = tt$logFC, p = tt$P.Value)
}))
st <- st[!is.na(logFC)]
# 与 mRNA 方向一致性
st <- merge(st, mrna_dir[, .(cancer, gene, dir_mrna)], by.x = c("cohort","gene"),
            by.y = c("cancer","gene"), all.x = TRUE)
st[, agree := !is.na(dir_mrna) & sign(logFC) == dir_mrna]
fwrite(st, file.path(outdir, "fig1F_protein_stats.csv"))

st[, gene := factor(gene, levels = rev(ENZYME_ORDER <- c("HAT1","KAT2A","KAT2B","CREBBP","EP300",
  "KAT5","KAT6A","KAT6B","KAT7","KAT8","CLOCK","KAT14","ESCO1","ESCO2","ATAT1",
  "HDAC1","HDAC2","HDAC3","HDAC4","HDAC5","HDAC6","HDAC7","HDAC8","HDAC9","HDAC10",
  "HDAC11","SIRT1","SIRT2","SIRT3","SIRT4","SIRT5","SIRT6","SIRT7")))]
st[, lab := ifelse(agree & p < 0.05, "*", "")]

pF <- ggplot(st, aes(x = cohort, y = gene)) +
  geom_point(aes(size = p, colour = ifelse(logFC > 0, "UP", "DOWN"))) +
  geom_text(aes(label = lab), vjust = 0.75, size = 3.2) +
  scale_colour_manual(values = c(UP = "#F5886B", DOWN = "#62BB9F"), name = "Regulation") +
  scale_size_continuous(range = c(0.5, 4), trans = "log10",
                        breaks = c(0.05, 0.01, 0.001, 1e-06), name = "p value") +
  labs(x = NULL, y = NULL) + theme_pub(8) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
save_fig(pF, "fig1F_protein_tn", w = 4.4, h = 7.6, dir = outdir)
cat("Fig1E/F done\n")
