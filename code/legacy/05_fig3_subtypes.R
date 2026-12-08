# =============================================================================
# 05_fig3_subtypes.R —— Fig 3：基于 110 个底物表达谱的 9 癌种分子分型
# 用途：对 9 个癌种分别用 ConsensusClusterPlus 基于 110 个候选底物表达谱分型，
#       比较亚型 OS（Fig 3A），统计各酶底物在差预后亚型中的上调/下调
#       （Fig 3B），并对差异底物做 KEGG 富集（Fig 3C），最后取四癌种共享通路（Fig 3D）。
# 输入：<PANCAN>/TCGAdata_TPM/TCGA-*.txt、<PANCAN>/OS.txt、inputs/derived/DataS8.csv
# 输出：results/03_fig3/*.csv、fig3A_km.pdf/png、fig3B_enzyme_direction.*、
#       fig3C_kegg_heatmap.*、fig3D_venn.*
# 依赖包：ConsensusClusterPlus、limma、survival、survminer、clusterProfiler、ggVennDiagram
# 关键口径：输入为 log2(TPM+1)；k=2（原文仅展示 C1/C2）；reps=1000、pItem=0.8；
#           差异底物 limma FDR<0.05；KEGG 用 clusterProfiler（BH 校正）。
# =============================================================================

source(Sys.getenv("BCMC_COMMON_R", unset = file.path("code", "legacy", "00_common.R")))
suppressPackageStartupMessages({
  library(ConsensusClusterPlus); library(limma); library(survival)
  library(survminer); library(clusterProfiler); library(org.Hs.eg.db)
  library(ggvenn); library(patchwork)
})
set.seed(42)

outdir <- file.path(RES, "03_fig3"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
subs <- fread(file.path(INPUT, "derived", "substrates_110.csv"))$substrate
s8   <- fread(file.path(INPUT, "derived", "DataS8.csv"))
os   <- read_surv("OS")

CANCERS9 <- c("BLCA","BRCA","COAD","KIRC","LGG","LIHC","LUAD","SARC","UCEC")

km_plots <- list(); dir_tabs <- list(); kegg_tabs <- list(); cluster_tabs <- list()

for (cn in CANCERS9) {
  dt <- read_tcga_tpm(cn, genes = subs)
  type <- attr(dt, "sample_type")
  tum <- names(type)[type == "Tumor"]
  mat <- log2(as.matrix(dt[, tum, drop = FALSE]) + 1)
  rownames(mat) <- dt$gene
  mat <- mat[!duplicated(rownames(mat)), , drop = FALSE]
  keep <- apply(mat, 1, sd) > 0
  mat <- mat[keep, , drop = FALSE]
  cat(cn, "substrates:", nrow(mat), "/", length(subs), " tumors:", ncol(mat), "\n")

  # ---- 分型 ----
  cc_dir <- file.path(TEMP, "ccp", cn); dir.create(cc_dir, recursive = TRUE, showWarnings = FALSE)
  oldwd <- getwd(); setwd(cc_dir)
  cc <- ConsensusClusterPlus(as.matrix(mat), maxK = 3, reps = 1000, pItem = 0.8,
                             pFeature = 1, clusterAlg = "km", distance = "euclidean",
                             plot = "png", verbose = FALSE, seed = 42)
  setwd(oldwd)
  # maxK=2 会触发 clusterTrackingPlot 的 1:nrow(m) 报错（ConsensusClusterPlus 已知问题），
  # 故跑 maxK=3 后取 k=2 的解，与原文展示的 C1/C2 两分型一致
  cl <- cc[[2]]$consensusClass
  cluster_tabs[[cn]] <- data.table(cancer = cn, sample = names(cl), cluster = paste0("C", cl[names(cl)]))

  # ---- 生存 ----
  pid <- substr(names(cl), 1, 12)
  os_sub <- os[match(pid, os$ID), ]
  ok <- !is.na(os_sub$status) & !is.na(os_sub$time) & os_sub$time > 0
  d <- data.frame(time = os_sub$time[ok], status = os_sub$status[ok],
                  cluster = factor(paste0("C", cl[names(cl)])[ok]))
  fit <- survfit(Surv(time, status) ~ cluster, data = d)
  lr  <- survdiff(Surv(time, status) ~ cluster, data = d)
  p   <- pchisq(lr$chisq, 1, lower.tail = FALSE)
  km_plots[[cn]] <- ggsurvplot(fit, data = d, pval = sprintf("p = %.3f", p),
                               risk.table = FALSE, legend.title = "",
                               palette = c("#E7A02C", "#4F7DB5"),
                               xlab = "Time in months", ylab = "Overall Survival",
                               censor = FALSE, size = 0.8, ggtheme = theme_pub(9))$plot +
    ggtitle(cn)
  # 差预后簇 = 中位生存更短的簇
  med <- summary(fit)$table[, "median"]
  if (!any(is.finite(med))) {
    warning(cn, ": neither cluster reaches median OS; omit outcome-directed downstream comparison.")
    next
  }
  # summary(fit)$table 的行名形如 "cluster=C1"，需去掉前缀再与簇标签比较
  poor <- sub("^cluster=", "", names(med)[which.min(med)])

  # ---- 亚型间差异底物（limma）----
  grp <- factor(ifelse(paste0("C", cl[names(cl)]) == poor, "Poor", "Good"),
                levels = c("Good", "Poor"))
  design <- model.matrix(~ grp)
  fit2 <- eBayes(lmFit(mat, design))
  tt <- topTable(fit2, coef = "grpPoor", number = Inf, sort.by = "none")
  tt$gene <- rownames(tt)
  de <- as.data.table(tt)[adj.P.Val < 0.05]
  de <- merge(de, s8[, .(Substrate, Enzyme)], by.x = "gene", by.y = "Substrate", allow.cartesian = TRUE)

  # ---- Fig 3B：各酶的底物上调/下调比例 ----
  dir_tabs[[cn]] <- de[, .(n_up = sum(logFC > 0), n_down = sum(logFC < 0),
                           n_de = .N), by = Enzyme][, cancer := cn]
  dir_tabs[[cn]][, score := (n_up - n_down) / pmax(n_de, 1)]

  # ---- Fig 3C：KEGG 富集 ----
  if (nrow(de) >= 5) {
    eg <- bitr(unique(de$gene), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
    tested <- bitr(rownames(mat), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
    kk <- tryCatch(enrichKEGG(eg$ENTREZID, universe = tested$ENTREZID,
                              organism = "hsa", pvalueCutoff = 1,
                              qvalueCutoff = 1), error = function(e) NULL)
    if (!is.null(kk) && nrow(as.data.frame(kk)) > 0) {
      kdf <- as.data.frame(kk)
      kegg_tabs[[cn]] <- data.table(cancer = cn, ID = kdf$ID, Description = kdf$Description,
                                    p.adjust = kdf$p.adjust, Count = kdf$Count)
    }
  }
  fwrite(de, file.path(outdir, paste0("DE_substrates_", cn, ".csv")))
}

clusters <- rbindlist(cluster_tabs); fwrite(clusters, file.path(outdir, "clusters.csv"))
dirs <- rbindlist(dir_tabs, fill = TRUE); fwrite(dirs, file.path(outdir, "enzyme_substrate_direction.csv"))
kegg <- rbindlist(kegg_tabs, fill = TRUE); fwrite(kegg, file.path(outdir, "kegg_enrichment.csv"))

# ---- Fig 3A 拼图 ----
pA <- wrap_plots(km_plots, ncol = 3)
save_fig(pA, "fig3A_km", w = 10, h = 9, dir = outdir)

# ---- Fig 3B 热图 ----
dirs[, Enzyme := factor(Enzyme, levels = rev(intersect(rev(ENZYMES), unique(Enzyme))))]
pB <- ggplot(dirs, aes(x = cancer, y = Enzyme, fill = score)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_gradient2(low = "#4C78A8", mid = "#FFFFFF", high = "#F2C14E",
                       midpoint = 0, name = "Enrichment\nscore", limits = c(-1, 1),
                       oob = scales::squish) +
  labs(x = NULL, y = NULL) + theme_pub(9) +
  theme(panel.grid = element_blank())
save_fig(pB, "fig3B_enzyme_direction", w = 5.2, h = 7.6, dir = outdir)

# ---- Fig 3C 热图：取 9 癌种共同可检出的通路，-log10(FDR) ----
if (nrow(kegg) > 0) {
  kegg[, neglog := -log10(pmax(p.adjust, 1e-10))]
  top_paths <- kegg[, .(mean_neglog = mean(neglog)), by = .(ID, Description)][order(-mean_neglog)][1:25]
  kk <- kegg[ID %in% top_paths$ID]
  kk[, Description := factor(Description, levels = rev(top_paths$Description))]
  pC <- ggplot(kk, aes(x = cancer, y = Description, fill = neglog)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    scale_fill_gradient(low = "#FFFFFF", high = "#D7301F", name = "-log10(FDR)") +
    labs(x = NULL, y = NULL) + theme_pub(8) + theme(panel.grid = element_blank())
  save_fig(pC, "fig3C_kegg_heatmap", w = 6.5, h = 7.5, dir = outdir)
}

# ---- Fig 3D：四癌种共享通路 Venn ----
four <- c("COAD","KIRC","LIHC","LUAD")
sets <- lapply(four, function(x) kegg[cancer == x & p.adjust < 0.05, ID])
names(sets) <- four
if (all(lengths(sets) > 0)) {
  pD <- ggvenn(sets, fill_color = c("#F2B8C6","#C6D8F0","#CBE7D3","#F5E1A4"),
               stroke_size = 0.4, set_name_size = 4) +
    ggtitle("Shared KEGG pathways")
  save_fig(pD, "fig3D_venn", w = 5, h = 4.5, dir = outdir)
}
cat("Fig3 done\n")
