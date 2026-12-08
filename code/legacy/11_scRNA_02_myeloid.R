# =============================================================================
# 11_scRNA_02_myeloid.R —— Fig 5I-5J：髓系再聚类与亚型注释
# 用途：取 atlas 的 Myeloid 细胞（7,329），PCA 30 / res 0.8 再聚类，用
#       DataS12.csv 的各亚型特征基因给每个簇打分并命名（Macro_SPP1 等），
#       出 UMAP 与 marker 点图。
# 输入：data/processed/scrna_atlas.qs2
#       inputs/derived/DataS12.csv（髓系亚型 marker 表）
# 输出：results/05_scRNA/fig5I_umap_myeloid.{pdf,png}
#       results/05_scRNA/fig5J_dotplot_myeloid.{pdf,png}
#       results/05_scRNA/fig5I_myeloid_cluster_annotation.csv
#       results/05_scRNA/fig5I_myeloid_umap_coordinates.csv
#       results/05_scRNA/fig5J_myeloid_marker_dotplot_data.csv
#       logs/11_scRNA_02_myeloid.log
# 口径：PCA 30、resolution 0.8、UMAP dims 1:30；簇 → 亚型按 DataS12 特征基因
#       在簇内的平均表达（按亚型跨簇 z 标准化）取最大者。
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
  library(Matrix)
  library(data.table)
  library(ggplot2)
  library(RColorBrewer)
})

# Resolve the shared configuration after relocation; no author-machine paths.
.root <- Sys.getenv("BCMC_PROJECT_ROOT", unset = getwd())
.sources <- c(file.path(.root, "scripts", "00_common.R"),
              file.path(.root, "code", "legacy", "00_common.R"),
              file.path(.root, "code", "legacy", "scripts", "00_common.R"))
.args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(.args)) .sources <- c(file.path(dirname(normalizePath(sub("^--file=", "", .args[1]))), "00_common.R"), .sources)
.sources <- .sources[file.exists(.sources)]
if (!length(.sources)) stop("Cannot find 00_common.R; set BCMC_PROJECT_ROOT or run from project root")
source(.sources[1], encoding = "UTF-8")

SC_RES <- file.path(RES, "05_scRNA")
PROC   <- file.path(DATA, "processed")

LOG <- file.path(LOGS, "11_scRNA_02_myeloid.log")
sink(LOG, split = TRUE)
on.exit(sink(), add = TRUE)
logmsg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "-", ..., "\n")
t_start <- Sys.time()

logmsg("START 11_scRNA_02_myeloid.R")
set.seed(42)

# ---- 一、取髓系细胞 ----
atlas <- qs_read(file.path(PROC, "scrna_atlas.qs2"), nthreads = 8)
md <- atlas$seurat@meta.data
mye_cells <- rownames(md)[md$celltype == "Myeloid"]
logmsg("myeloid cells:", length(mye_cells))
mye <- subset(atlas$seurat, cells = mye_cells)
rm(atlas); gc(verbose = FALSE)
mye <- DietSeurat(mye, assays = "RNA", dimreducs = NULL, graphs = NULL,
                  layers = c("counts", "data"))

# ---- 二、再聚类 ----
mye <- NormalizeData(mye, normalization.method = "LogNormalize",
                     scale.factor = 10000, verbose = FALSE)
mye <- FindVariableFeatures(mye, selection.method = "vst", nfeatures = 2000,
                            verbose = FALSE)
mye <- ScaleData(mye, features = VariableFeatures(mye), verbose = FALSE)
mye <- RunPCA(mye, features = VariableFeatures(mye), npcs = 30,
              seed.use = 42, verbose = FALSE)
mye <- FindNeighbors(mye, dims = 1:30, verbose = FALSE)
mye <- FindClusters(mye, resolution = 0.8, random.seed = 42, verbose = FALSE)
mye <- RunUMAP(mye, dims = 1:30, seed.use = 42, verbose = FALSE)
n_clust <- length(unique(mye$seurat_clusters))
logmsg("myeloid re-clustering:", n_clust, "clusters")
print(table(mye$seurat_clusters))

# ---- 三、DataS12 亚型特征基因 ----
# 注：DataS12 的 gene 列存在重名保护后缀（如 DNASE1L3 -> DNASE1L31、
#     HLA-DPB1 -> HLA-DPB11）。这里用 org.Hs.eg.db 的官方 SYMBOL 表做
#     保守还原：原名本身是官方符号就保留（不在本对象里即弃用），
#     否则逐个去掉末尾数字，直到命中官方符号。
suppressPackageStartupMessages(library(org.Hs.eg.db))
hgnc <- AnnotationDbi::keys(org.Hs.eg.db, keytype = "SYMBOL")
valid_atlas <- rownames(mye)
norm_gene <- function(x) {
  if (x %in% valid_atlas) return(x)
  if (x %in% hgnc) return(NA_character_)
  s <- x
  while (grepl("[0-9]$", s)) {
    s <- sub("[0-9]$", "", s)
    if (s %in% hgnc) return(if (s %in% valid_atlas) s else NA_character_)
  }
  NA_character_
}

d12 <- fread(file.path(INPUT, "derived/DataS12.csv"), data.table = FALSE)
d12$gene_raw <- d12$gene
d12$gene <- vapply(d12$gene_raw, norm_gene, character(1), USE.NAMES = FALSE)
logmsg("DataS12 genes mapped to atlas: ", sum(!is.na(d12$gene)), "/", nrow(d12))
d12 <- d12[!is.na(d12$gene), ]
d12 <- d12[d12$p_val_adj < 0.05 & d12$avg_log2FC > 0.5, ]
# 去掉核糖体/线粒体/常规污染基因，避免打分被技术因素主导
drop_pat <- "^(RP[SL][0-9]|MT-|MALAT1$|XIST$|NEAT1$)"
d12 <- d12[!grepl(drop_pat, d12$gene), ]
subs <- sort(unique(d12$subtypes))
marker_list <- lapply(subs, function(s) {
  x <- d12[d12$subtypes == s, ]
  x <- x[order(-x$avg_log2FC), ]
  head(unique(x$gene), 30)
})
names(marker_list) <- subs
cat("subtypes:", paste(subs, collapse = ", "), "\n")
cat("markers per subtype:", sapply(marker_list, length), "\n")

# ---- 四、簇级打分并命名 ----
expr <- LayerData(mye, assay = "RNA", layer = "data")
cl <- as.character(mye$seurat_clusters)
cl_levels <- as.character(sort(unique(as.integer(cl))))
m <- matrix(NA_real_, nrow = length(subs), ncol = length(cl_levels),
            dimnames = list(subs, cl_levels))
for (s in subs) {
  g <- marker_list[[s]]
  for (cc in cl_levels) {
    idx <- cl == cc
    m[s, cc] <- mean(Matrix::rowMeans(expr[g, idx, drop = FALSE]))
  }
}
z <- t(scale(t(m)))                       # 每个亚型跨簇 z 标准化
z[is.na(z)] <- 0
fwrite(data.frame(subtype = rownames(z), as.data.frame(z), check.names = FALSE),
       file.path(SC_RES, "fig5I_myeloid_subtype_scores.csv"))
assign_sub <- rownames(z)[apply(z, 2, which.max)]
margin <- apply(z, 2, function(v) sort(v, decreasing = TRUE)[1] -
                  sort(v, decreasing = TRUE)[2])

ann <- data.frame(cluster = cl_levels, assigned_subtype = assign_sub,
                  score = round(apply(z, 2, max), 3),
                  margin = round(margin, 3),
                  n_cells = as.integer(table(factor(cl, levels = cl_levels))))
print(ann)

# 每个簇映射到 DataS12 的 13 个亚型之一；同一亚型可对应多个簇
ann$subtype_label <- ann$assigned_subtype
fwrite(ann, file.path(SC_RES, "fig5I_myeloid_cluster_annotation.csv"))

# 簇-样本一致性（判断再聚类是否被样本批次主导）
ss <- table(cluster = cl, sample = mye$sample)
conc <- data.frame(
  cluster = rownames(ss),
  n_cells = as.integer(rowSums(ss)),
  dominant_sample = colnames(ss)[apply(ss, 1, which.max)],
  dominant_fraction = round(apply(ss, 1, function(v) max(v) / sum(v)), 3)
)
fwrite(conc, file.path(SC_RES, "fig5I_cluster_sample_concordance.csv"))
logmsg("myeloid clusters with dominant sample fraction > 0.5: ",
       sum(conc$dominant_fraction > 0.5), "/", nrow(conc))

lab <- ann$subtype_label[match(cl, ann$cluster)]
mye$myeloid_subtype <- lab
logmsg("assigned subtypes:", length(unique(lab)), "; clusters:", n_clust)

# ---- 五、Fig 5I：UMAP ----
umap <- as.data.frame(Embeddings(mye, "umap"))
colnames(umap) <- c("UMAP_1", "UMAP_2")
umap$cell <- rownames(umap)
umap$cluster <- cl
umap$subtype <- lab
fwrite(umap, file.path(SC_RES, "fig5I_myeloid_umap_coordinates.csv"))

ann$cluster_num <- as.integer(ann$cluster)
sub_levels <- unique(ann$subtype_label[order(ann$cluster_num)])
pal <- setNames(grDevices::colorRampPalette(RColorBrewer::brewer.pal(12, "Paired"))(length(sub_levels)),
                sub_levels)
umap$subtype <- factor(umap$subtype, levels = sub_levels)

pI <- ggplot(umap, aes(UMAP_1, UMAP_2, colour = subtype)) +
  geom_point(size = 0.35, stroke = 0, alpha = 0.85) +
  scale_colour_manual(values = pal, name = "Myeloid subtype") +
  guides(colour = guide_legend(override.aes = list(size = 3), ncol = 1)) +
  labs(title = sprintf("Myeloid cells (n = %s, %d clusters, %d subtypes)",
                       format(ncol(mye), big.mark = ","), n_clust,
                       length(sub_levels)),
       x = "UMAP_1", y = "UMAP_2") +
  theme_pub(9) + theme(legend.text = element_text(size = 7),
                       legend.title = element_text(size = 8))
save_fig(pI, "fig5I_umap_myeloid", w = 7.4, h = 5.2, dir = SC_RES)
logmsg("fig5I saved")

# ---- 六、Fig 5J：marker 点图 ----
top_genes <- character(0)
block_n <- integer(0)
for (s in sub_levels) {
  g <- head(marker_list[[s]], 3)
  g <- g[g %in% rownames(mye)]
  g <- setdiff(g, top_genes)
  top_genes <- c(top_genes, g)
  block_n[s] <- length(g)
}
bounds <- if (length(block_n) > 1) cumsum(block_n)[-length(block_n)] + 0.5 else NULL
mye$myeloid_subtype <- factor(mye$myeloid_subtype, levels = sub_levels)
Idents(mye) <- "myeloid_subtype"
pJ <- DotPlot(mye, features = top_genes, group.by = "myeloid_subtype",
              cols = c("#F2F2F2", "#B2182B"), dot.scale = 3.6) +
  RotatedAxis() +
  geom_vline(xintercept = bounds, linetype = 2, colour = "grey75",
             linewidth = 0.25) +
  labs(title = "Myeloid subtype markers (Data S12)", x = NULL, y = NULL) +
  theme_pub(8) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.2))
save_fig(pJ, "fig5J_dotplot_myeloid", w = 9.5, h = 4.6, dir = SC_RES)
fwrite(pJ$data, file.path(SC_RES, "fig5J_myeloid_marker_dotplot_data.csv"))
logmsg("fig5J saved")

# ---- 七、子类型注释表已在上方写出；不再另存对象（仅交付 CSV）----
logmsg("cluster annotation written to fig5I_myeloid_cluster_annotation.csv")
logmsg("DONE; elapsed",
       round(difftime(Sys.time(), t_start, units = "mins"), 1), "min")
