# =============================================================================
# 11_scRNA_01_malignant_aiscore.R —— Fig 5E-5F：恶性上皮再聚类 + 5 种 AIScore
# 用途：从 atlas 取上皮细胞，按 CNV 分数确认恶性，重新聚类（PCA 30, res 0.8），
#       用 5 种算法（AddModuleScore / AUCell / ssGSEA / singscore / UCell）
#       计算 110 个 AIScore 底物基因的活性，按「≥3 种方法高于各自中位」定义
#       Epi_AIScoreH，其余为 Epi_AIScoreL。
# 输入：data/processed/scrna_atlas.qs2
#       results/05_scRNA/fig5D_cnv_scores.csv
#       inputs/derived/DataS8.csv（AIScore 基因集 = unique(Substrate)）
# 输出：data/processed/scrna_malignant.qs2
#       results/05_scRNA/fig5E_umap_malignant.{pdf,png}
#       results/05_scRNA/fig5F_bubble_aiscore.{pdf,png}
#       results/05_scRNA/fig5E_malignant_criteria.csv
#       results/05_scRNA/fig5E_umap_coordinates.csv
#       results/05_scRNA/fig5E_cluster_cellstate.csv
#       results/05_scRNA/fig5F_aiscore_cell_scores.csv
#       results/05_scRNA/fig5F_aiscore_cluster_summary.csv
#       logs/11_scRNA_01_malignant_aiscore.log
# 依赖：Seurat 6.0.0、qs2 0.3.1、AUCell 1.32.0、GSVA 2.4.4、
#       singscore 1.30.0、UCell 2.14.0
# 口径：恶性判据 = 上皮细胞 CNV 分数 > 上皮内中位（来源注释无显式 malignant
#       标签，"原注释为恶性上皮"分支贡献 0 个细胞）；PCA 30；FindClusters
#       resolution 0.8；UMAP dims 1:30。
#       批次校正：首次按要求仅做 PCA 30 未校正时，25 个簇中 23 个由单一样本
#       主导（fig5E_cluster_sample_concordance.csv，多数 >0.95），属样本伪影；
#       故按 atlas 建库同一口径加入 Harmony(group.by="sample", dims=1:30)
#       后再聚类，其余参数（PCA 30 / res 0.8）不变。
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
  library(Matrix)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(AUCell)
  library(GSVA)
  library(singscore)
  library(UCell)
})

PROJ <- "d:/AAA生信课程/论文复现/016"
setwd(PROJ)
source("scripts/00_common.R")

SC_RES <- file.path(RES, "05_scRNA")
PROC   <- file.path(DATA, "processed")
dir.create(SC_RES, showWarnings = FALSE, recursive = TRUE)

LOG <- file.path(LOGS, "11_scRNA_01_malignant_aiscore.log")
sink(LOG, split = TRUE)
on.exit(sink(), add = TRUE)
logmsg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "-", ..., "\n")
t_start <- Sys.time()

logmsg("START 11_scRNA_01_malignant_aiscore.R")
set.seed(42)

# ---- 一、读 atlas，取上皮细胞 ----
atlas <- qs_read(file.path(PROC, "scrna_atlas.qs2"), nthreads = 8)
obj_all <- atlas$seurat
md_all <- obj_all@meta.data
logmsg("atlas cells:", ncol(obj_all), "; epithelial:",
       sum(md_all$celltype == "Epithelial"))

epi_cells <- rownames(md_all)[md_all$celltype == "Epithelial"]
epi <- subset(obj_all, cells = epi_cells)
rm(obj_all); gc(verbose = FALSE)
epi <- DietSeurat(epi, assays = "RNA", dimreducs = NULL, graphs = NULL,
                  layers = c("counts", "data"))
logmsg("epithelial subset:", ncol(epi), "cells x", nrow(epi), "genes")

# ---- 二、CNV 分数确认恶性 ----
cnv <- fread(file.path(SC_RES, "fig5D_cnv_scores.csv"), data.table = FALSE)
stopifnot(all(epi_cells %in% cnv$cell))
cnv <- cnv[match(epi_cells, cnv$cell), ]
stopifnot(identical(cnv$cell, colnames(epi)))
epi$cnv_score <- cnv$cnv_score

cnv_med <- median(epi$cnv_score)
malig_flag <- epi$cnv_score > cnv_med
# 来源注释为 GSE132465/GSE144735 的 Cell_type，只有 "Epithelial cells"，
# 无显式 malignant 标签；atlas 建库时已仅保留 Class == "Tumor" 的细胞。
annotated_malignant <- rep(FALSE, ncol(epi))
malig <- malig_flag | annotated_malignant

crit <- data.frame(
  item = c("epithelial_cells_total", "cnv_score_median",
           "epithelial_cnv_gt_median", "epithelial_cnv_le_median",
           "annotated_malignant_epithelium",
           "malignant_cells_final", "malignant_fraction_of_epithelium",
           "criterion"),
  value = c(ncol(epi), round(cnv_med, 6),
            sum(malig_flag), sum(!malig_flag), sum(annotated_malignant),
            sum(malig), round(sum(malig) / ncol(epi), 4),
            NA)
)
crit$value <- as.character(crit$value)
crit$value[crit$item == "criterion"] <-
  "CNV score > median of epithelial cells OR original malignant annotation (none present)"
fwrite(crit, file.path(SC_RES, "fig5E_malignant_criteria.csv"))
print(crit)
logmsg("malignant epithelial cells:", sum(malig), "/", ncol(epi),
       "(CNV median =", round(cnv_med, 5), ")")

mal <- subset(epi, cells = colnames(epi)[malig])
rm(epi); gc(verbose = FALSE)

# ---- 三、重新聚类（PCA 30, resolution 0.8）----
mal <- NormalizeData(mal, normalization.method = "LogNormalize",
                     scale.factor = 10000, verbose = FALSE)
mal <- FindVariableFeatures(mal, selection.method = "vst", nfeatures = 2000,
                            verbose = FALSE)
mal <- ScaleData(mal, features = VariableFeatures(mal), verbose = FALSE)
mal <- RunPCA(mal, features = VariableFeatures(mal), npcs = 30,
              seed.use = 42, verbose = FALSE)
mal <- harmony::RunHarmony(mal, group.by.vars = "sample", dims.use = 1:30,
                           reduction = "pca", reduction.save = "harmony",
                           seed.use = 42, verbose = FALSE)
mal <- FindNeighbors(mal, reduction = "harmony", dims = 1:30, verbose = FALSE)
mal <- FindClusters(mal, resolution = 0.8, random.seed = 42, verbose = FALSE)
mal <- RunUMAP(mal, reduction = "harmony", dims = 1:30, seed.use = 42,
               verbose = FALSE)
n_clust <- length(unique(mal$seurat_clusters))
logmsg("re-clustering done: ", n_clust, " clusters (res 0.8, PCA 30)")
print(table(mal$seurat_clusters))

mal$malig_cluster <- factor(as.character(mal$seurat_clusters),
                            levels = as.character(sort(unique(as.integer(
                              as.character(mal$seurat_clusters))))))

# ---- 四、AIScore 基因集（110 个底物，取 atlas 中存在的）----
d8 <- fread(file.path(INPUT, "derived/DataS8.csv"))
ai_genes_all <- unique(d8$Substrate)
ai_genes <- ai_genes_all[ai_genes_all %in% rownames(mal)]
logmsg("AIScore genes: ", length(ai_genes_all), " total; ",
       length(ai_genes), " present in object; missing: ",
       paste(setdiff(ai_genes_all, ai_genes), collapse = ","))
stopifnot(length(ai_genes) >= 100)

expr_log <- LayerData(mal, assay = "RNA", layer = "data")
expr_cnt <- LayerData(mal, assay = "RNA", layer = "counts")

scores <- data.frame(cell = colnames(mal), stringsAsFactors = FALSE)

# (1) AddModuleScore
t0 <- Sys.time()
mal <- AddModuleScore(mal, features = list(AIScore = ai_genes),
                      name = "AIScore_AddModuleScore", seed = 42)
scores$AddModuleScore <- mal$AIScore_AddModuleScore1
logmsg("AddModuleScore done:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min")

# (2) AUCell（counts 排序）
t0 <- Sys.time()
rankings <- AUCell_buildRankings(expr_cnt, plotStats = FALSE, nCores = 1)
auc <- AUCell_calcAUC(list(AIScore = ai_genes), rankings, nCores = 1,
                      aucMaxRank = ceiling(0.05 * nrow(expr_cnt)))
scores$AUCell <- as.numeric(getAUC(auc)["AIScore", colnames(mal)])
logmsg("AUCell done:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min")
rm(rankings, auc); gc(verbose = FALSE)

# (3) ssGSEA (GSVA)
t0 <- Sys.time()
mat_log <- as.matrix(expr_log)
param <- ssgseaParam(mat_log, list(AIScore = ai_genes), normalize = TRUE,
                     verbose = FALSE)
ss <- gsva(param, verbose = FALSE)
scores$ssGSEA <- as.numeric(ss["AIScore", colnames(mal)])
logmsg("ssGSEA done:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min")

# (4) singscore
t0 <- Sys.time()
rank_data <- rankGenes(mat_log)
sc <- simpleScore(rankData = rank_data, upSet = ai_genes,
                  centerScore = TRUE, knownDirection = TRUE)
scores$singscore <- as.numeric(sc$TotalScore[match(colnames(mal), rownames(sc))])
logmsg("singscore done:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min")
rm(mat_log, rank_data); gc(verbose = FALSE)

# (5) UCell
t0 <- Sys.time()
mal <- AddModuleScore_UCell(mal, features = list(AIScore = ai_genes),
                            name = "_UCell", ncores = 1, slot = "counts")
scores$UCell <- mal$AIScore_UCell
logmsg("UCell done:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min")

methods <- c("AddModuleScore", "AUCell", "ssGSEA", "singscore", "UCell")
stopifnot(all(methods %in% names(scores)))
stopifnot(!anyNA(scores[, methods]))

# ---- 五、≥3 种方法高于各自中位 → Epi_AIScoreH ----
med <- sapply(scores[, methods], median)
hi <- sapply(methods, function(m) scores[[m]] > med[[m]])
n_hi <- rowSums(hi)
scores$n_methods_high <- n_hi
scores$cellstate <- ifelse(n_hi >= 3, "Epi_AIScoreH", "Epi_AIScoreL")
scores$malig_cluster <- as.character(mal$malig_cluster)
scores$sample <- mal$sample
scores$patient <- mal$patient
scores$cnv_score <- mal$cnv_score
logmsg("Epi_AIScoreH:", sum(scores$cellstate == "Epi_AIScoreH"),
       "; Epi_AIScoreL:", sum(scores$cellstate == "Epi_AIScoreL"))

mal$cellstate <- scores$cellstate[match(colnames(mal), scores$cell)]
mal$n_methods_high <- scores$n_methods_high[match(colnames(mal), scores$cell)]

fwrite(scores, file.path(SC_RES, "fig5F_aiscore_cell_scores.csv"))

# ---- 六、Fig 5E：UMAP by cluster ----
umap <- as.data.frame(Embeddings(mal, "umap"))
colnames(umap) <- c("UMAP_1", "UMAP_2")
umap$cell <- rownames(umap)
umap$cluster <- factor(as.character(mal$malig_cluster),
                       levels = levels(mal$malig_cluster))
umap$cellstate <- mal$cellstate
fwrite(umap, file.path(SC_RES, "fig5E_umap_coordinates.csv"))

cl_levels <- levels(mal$malig_cluster)
n_cl <- length(cl_levels)
pal <- setNames(scales::hue_pal()(n_cl), cl_levels)

pE <- ggplot(umap, aes(UMAP_1, UMAP_2, colour = cluster)) +
  geom_point(size = 0.3, stroke = 0) +
  scale_colour_manual(values = pal, name = "Cluster") +
  guides(colour = guide_legend(override.aes = list(size = 3), ncol = 2)) +
  labs(title = sprintf("Malignant epithelial cells (n = %s, %d clusters)",
                       format(ncol(mal), big.mark = ","), n_cl),
       x = "UMAP_1", y = "UMAP_2") +
  theme_pub(9) + theme(legend.text = element_text(size = 7),
                       legend.title = element_text(size = 8))
save_fig(pE, "fig5E_umap_malignant", w = 6.6, h = 5.2, dir = SC_RES)
logmsg("fig5E saved")

# ---- 七、Fig 5F：cluster x method 气泡图 ----
cl_tab <- as.data.frame(table(cluster = scores$malig_cluster))
cl_tab$cluster <- as.character(cl_tab$cluster)
cl_tab <- cl_tab[order(as.integer(cl_tab$cluster)), ]
cl_levels_ord <- cl_tab$cluster

bub <- NULL
for (m in methods) {
  z <- as.numeric(scale(scores[[m]]))
  for (cl in cl_levels_ord) {
    idx <- scores$malig_cluster == cl
    bub <- rbind(bub, data.frame(
      cluster = cl, method = m,
      pct_high = 100 * mean(scores[[m]][idx] > med[[m]]),
      mean_z = mean(z[idx]),
      n_cells = sum(idx)
    ))
  }
}
bub$cluster <- factor(bub$cluster, levels = rev(cl_levels_ord))
bub$method <- factor(bub$method, levels = methods)
fwrite(bub, file.path(SC_RES, "fig5F_aiscore_cluster_summary.csv"))

pF <- ggplot(bub, aes(x = method, y = cluster)) +
  geom_point(aes(size = pct_high, colour = mean_z)) +
  scale_size_area(max_size = 7, name = "% cells > median") +
  scale_colour_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, name = "Mean z-score") +
  labs(title = "AIScore activity across malignant epithelial clusters",
       x = NULL, y = "Cluster") +
  theme_pub(9) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8.5),
        plot.margin = margin(5, 5, 14, 5),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.2))
save_fig(pF, "fig5F_bubble_aiscore", w = 5.6, h = 4.9, dir = SC_RES)
logmsg("fig5F saved")

# ---- 八、簇级汇总表 ----
cl_sum <- aggregate(cbind(n_cells = rep(1, nrow(scores))),
                    by = list(cluster = scores$malig_cluster,
                              cellstate = scores$cellstate), FUN = sum)
fwrite(cl_sum, file.path(SC_RES, "fig5E_cluster_cellstate.csv"))
print(cl_sum)

# ---- 九、落盘 scrna_malignant.qs2 ----
mal_out <- list(
  seurat = mal,
  meta = mal@meta.data[, c("cohort", "sample", "patient", "cnv_score",
                           "malig_cluster", "cellstate", "n_methods_high")],
  aiscore_genes = ai_genes,
  aiscore_genes_missing = setdiff(ai_genes_all, ai_genes),
  score_methods = methods,
  score_medians = med,
  criteria = crit,
  params = list(pca_dims = 30, resolution = 0.8, n_clusters = n_cl,
                batch_correction = "Harmony on sample (dims 1:30)",
                high_rule = ">=3 of 5 methods above their own median")
)
qs_save(mal_out, file.path(PROC, "scrna_malignant.qs2"), nthreads = 8)
logmsg("saved data/processed/scrna_malignant.qs2")

rm(mal_out, mal); gc(verbose = FALSE)
chk <- qs_read(file.path(PROC, "scrna_malignant.qs2"), nthreads = 8)
stopifnot(ncol(chk$seurat) == nrow(scores))
stopifnot(all(chk$seurat$cellstate %in% c("Epi_AIScoreH", "Epi_AIScoreL")))
logmsg("RELOAD OK:", ncol(chk$seurat), "cells;",
       paste(names(table(chk$seurat$cellstate)), table(chk$seurat$cellstate),
             sep = "=", collapse = ", "))

logmsg("DONE; elapsed",
       round(difftime(Sys.time(), t_start, units = "mins"), 1), "min")
