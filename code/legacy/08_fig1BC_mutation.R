# =============================================================================
# 08_fig1BC_mutation.R —— Fig 1B/1C：33 个乙酰化相关酶的体细胞突变图谱
# 用途：从 TCGA 泛癌 MC3 MAF 中提取 33 个酶，绘制
#       Fig 1B 前 10 突变酶的 oncoplot（含变异类型堆叠与百分比），
#       Fig 1C 各癌种的突变频率热图。
# 输入：data/GDC_MAF/mc3.v0.2.8.PUBLIC.maf
# 输出：results/02_fig1/fig1B_oncoplot.*、fig1C_mutation_freq.*、
#       mutation_freq_matrix.csv、top10_mutated_enzymes.csv
# 依赖包：maftools、data.table、ComplexHeatmap
# 关键口径：仅保留 33 个酶；突变频率 = 该癌种中带该基因突变的样本数 / 该癌种样本数。
# =============================================================================

source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({ library(maftools); library(ComplexHeatmap); library(circlize) })

outdir <- file.path(RES, "02_fig1"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
maf_file <- file.path(DATA, "GDC_MAF", "mc3.v0.2.8.PUBLIC.maf")

maf <- read.maf(maf = maf_file, verbose = FALSE)
cat("MAF samples:", length(unique(maf@data$Tumor_Sample_Barcode)), "\n")

# ---- 一、只保留 33 个酶 ----
sub <- subsetMaf(maf, genes = ENZYMES)
cat("enzyme-mutated samples:", length(unique(sub@data$Tumor_Sample_Barcode)), "\n")

# 癌种：MC3 MAF 无癌种列，用 TCGA 各癌种表达矩阵的样本 barcode 建立
# TSS(第 2 段) → 癌种 的映射；TSS 在多个癌种重复时取出现次数最多者。
tss_map <- rbindlist(lapply(CANCERS33, function(cn) {
  f <- file.path(PANCAN, "TCGAdata_TPM", paste0("TCGA-", cn, "_TPM.txt"))
  h <- strsplit(readLines(f, n = 1), "	")[[1]][-1]
  data.table(tss = substr(h, 6, 7), cancer = cn)
}))
tss_map <- tss_map[, .N, by = .(tss, cancer)][order(-N)][, .SD[1], by = tss]
sub@data[, cancer := tss_map$cancer[match(substr(Tumor_Sample_Barcode, 6, 7), tss_map$tss)]]
# 全部样本也打上癌种标签，作为突变频率的分母
maf@data[, cancer := tss_map$cancer[match(substr(Tumor_Sample_Barcode, 6, 7), tss_map$tss)]]

# ---- 二、Fig 1B：Top10 突变酶（横向堆叠条形，按变异类型着色）----
# 原文 1B 横轴为「突变数」，因此这里按变异记录计数（同一基因在同一肿瘤中
# 可有多条记录），并只保留编码区非同义变异，排除 Silent/Intron/UTR 等。
coding <- c("Missense_Mutation","Nonsense_Mutation","Frame_Shift_Del",
            "Frame_Shift_Ins","In_Frame_Del","In_Frame_Ins","Splice_Site",
            "Translation_Start_Site","Nonstop_Mutation")
mv <- sub@data[Variant_Classification %in% coding]
# 每个「基因 × 样本」只计一次，变异类型按严重程度取最靠前者
prio <- c("Nonsense_Mutation","Frame_Shift_Del","Frame_Shift_Ins","Splice_Site",
          "Translation_Start_Site","Nonstop_Mutation","In_Frame_Del","In_Frame_Ins",
          "Missense_Mutation")
mv[, pr := match(Variant_Classification, prio)]
mv <- mv[order(pr)][, .SD[1], by = .(gene = Hugo_Symbol, Tumor_Sample_Barcode)]
total_samples <- uniqueN(maf@data$Tumor_Sample_Barcode)

cnt <- mv[, .N, by = .(gene, cls = Variant_Classification)]
tot <- cnt[, .(n = sum(N)), by = gene][order(-n)]
top10 <- tot[1:10]
fwrite(tot, file.path(outdir, "top10_mutated_enzymes.csv"))

cnt[, gene := factor(gene, levels = rev(top10$gene))]
cnt <- cnt[!is.na(gene)]
cls_levels <- c("Missense_Mutation","Nonsense_Mutation","Frame_Shift_Del",
                "Splice_Site","Frame_Shift_Ins","In_Frame_Del","In_Frame_Ins",
                "Nonstop_Mutation","Translation_Start_Site")
cnt[, cls := factor(cls, levels = cls_levels)]
pal <- c("#4DAF4A","#E41A1C","#377EB8","#FF7F00","#984EA3","#FFFF33","#A65628","#F781BF","#999999")

pB <- ggplot(cnt, aes(x = N, y = gene, fill = cls)) +
  geom_col(width = 0.75) +
  geom_text(data = top10, aes(x = n + max(tot$n) * 0.02, y = gene,
                              label = sprintf("%.1f%%", 100 * n / total_samples)),
            inherit.aes = FALSE, hjust = 0, size = 3) +
  scale_fill_manual(values = pal, name = NULL, drop = TRUE) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = "No. of mutations", y = NULL) +
  theme_pub(9) + theme(legend.position = "right", legend.text = element_text(size = 7))
save_fig(pB, "fig1B_oncoplot", w = 8, h = 4.2, dir = outdir)

# ---- 三、Fig 1C：突变频率热图 ----
# 每个癌种的样本总数（MAF 中出现过突变的样本，作为分母的近似；
# 原文用 TCGA 各癌种全部样本数，本处用 MAF 覆盖样本数，差异记入偏离表）
n_samples <- maf@data[!is.na(cancer), .(n = uniqueN(Tumor_Sample_Barcode)), by = cancer]
n_mut <- sub@data[, .(n_mut = uniqueN(Tumor_Sample_Barcode)), by = .(cancer, Hugo_Symbol)]
freq <- merge(expand.grid(cancer = n_samples$cancer, gene = ENZYMES,
                          stringsAsFactors = FALSE),
              n_mut, by.x = c("cancer","gene"), by.y = c("cancer","Hugo_Symbol"),
              all.x = TRUE)
freq <- merge(freq, n_samples, by = "cancer", all.x = TRUE)
freq <- as.data.table(freq)
freq[is.na(n_mut), n_mut := 0]
freq[, pct := 100 * n_mut / n]
fwrite(freq, file.path(outdir, "mutation_freq_matrix.csv"))

# 去掉全部为 0 的癌种，按列顺序取 32 个癌种
m <- dcast(freq, gene ~ cancer, value.var = "pct", fill = 0)
mat <- as.matrix(m[, -1]); rownames(mat) <- m$gene
mat <- mat[ENZYMES, , drop = FALSE]
keep_c <- colSums(mat) > 0
mat <- mat[, keep_c, drop = FALSE]
mat <- mat[, order(colSums(mat), decreasing = TRUE), drop = FALSE]

col_fun <- colorRamp2(c(0, 5, 15), c("#F7F7F7", "#B39DDB", "#4A148C"))
p <- Heatmap(mat, name = "Frequency %", col = col_fun,
             cluster_rows = FALSE, cluster_columns = FALSE,
             row_names_side = "left", column_names_rot = 90,
             column_title = NULL, row_title = NULL,
             column_names_gp = gpar(fontsize = 6),
             row_names_gp = gpar(fontsize = 6.5),
             cell_fun = function(j, i, x, y, w, h, fill) {
               v <- mat[i, j]
               grid.text(sprintf("%.1f", v), x, y, gp = gpar(fontsize = 4.2))
             },
             width = unit(16, "cm"), height = unit(10, "cm"))
pdf(file.path(outdir, "fig1C_mutation_freq.pdf"), width = 12, height = 7)
draw(p); dev.off()
png(file.path(outdir, "fig1C_mutation_freq.png"), width = 3600, height = 2100, res = 300)
draw(p); dev.off()
cat("Fig1B/C done; cancers:", ncol(mat), "\n")
