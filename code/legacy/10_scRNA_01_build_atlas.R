# =============================================================================
# 10_scRNA_01_build_atlas.R —— COAD 肿瘤单细胞图谱（Fig 5A–5C 主体）
# 用途：读取 GSE132465(SMC) 与 GSE144735(KUL3) 的 raw UMI 矩阵与作者注释，
#       仅保留肿瘤样本（Class == "Tumor"），合并后按统一 Seurat 口径处理，
#       Harmony 按样本去批次，注释 9 大类细胞，出 Fig 5A/5B/5C 与统计表。
# 输入：data/single_cell/coad/raw/GSE132465/*.txt.gz、data/single_cell/coad/raw/GSE144735/*.txt.gz
# 输出：results/05_scRNA/fig5A_umap_major.{pdf,png}
#       results/05_scRNA/fig5B_dotplot_markers.{pdf,png}
#       results/05_scRNA/fig5C_proportion.{pdf,png}
#       results/05_scRNA/*.csv
#       data/processed/scrna_atlas_precnv.qs2（供 02 步骤做 CNV）
#       logs/10_scRNA_01_build_atlas.log
# 依赖：Seurat 6.0.0、harmony 1.2.4、qs2 0.3.1
# 口径：LogNormalize scale.factor=10000；2000 HVG；ScaleData(HVG)；
#       PCA 50；Harmony(sample)；FindNeighbors/FindClusters(res=0.8)；
#       RunUMAP(harmony)。近邻图与 UMAP 用 1:50（与原文 FindClusters 50 PC 一致）。
#       不做额外细胞过滤（原作者已 QC）。
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(qs2)
  library(Matrix)
  library(data.table)
  library(ggplot2)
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
dir.create(SC_RES, showWarnings = FALSE, recursive = TRUE)
dir.create(PROC, showWarnings = FALSE, recursive = TRUE)

LOG <- file.path(LOGS, "10_scRNA_01_build_atlas.log")
sink(LOG, split = TRUE)
on.exit(sink(), add = TRUE)

logmsg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "-", ..., "\n")
logmsg("START 10_scRNA_01_build_atlas.R")
set.seed(42)

# ---- 一、读注释，筛肿瘤样本 ----
coh <- list(
  SMC = list(
    label = "GSE132465 (SMC)",
    ann = file.path(DATA, "raw/GSE132465/GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz"),
    mat = file.path(DATA, "raw/GSE132465/GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz")
  ),
  KUL = list(
    label = "GSE144735 (KUL3)",
    ann = file.path(DATA, "raw/GSE144735/GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz"),
    mat = file.path(DATA, "raw/GSE144735/GSE144735_processed_KUL3_CRC_10X_raw_UMI_count_matrix.txt.gz")
  )
)

anno <- lapply(coh, function(x) {
  a <- fread(x$ann, data.table = FALSE)
  a <- a[a$Class == "Tumor", , drop = FALSE]
  a
})
for (nm in names(anno)) {
  logmsg(nm, "tumor cells:", nrow(anno[[nm]]),
         " samples:", length(unique(anno[[nm]]$Sample)),
         " patients:", length(unique(anno[[nm]]$Patient)))
}

# ---- 二、逐队列读矩阵并建 Seurat 对象 ----
# 说明：fread 的 select 只保留肿瘤细胞列，避免把全部 6.3 万列读成稠密表。
gene_raw <- list()
read_cohort <- function(nm) {
  a <- anno[[nm]]
  t0 <- Sys.time()
  dt <- fread(coh[[nm]]$mat, select = c("Index", a$Index), data.table = FALSE)
  logmsg(nm, "matrix read:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min")
  genes <- dt[[1]]
  gene_raw[[nm]] <<- genes
  m <- as.matrix(dt[, -1, drop = FALSE])
  rownames(m) <- genes
  storage.mode(m) <- "integer"
  rm(dt); gc(verbose = FALSE)
  mat <- Matrix(m, sparse = TRUE)
  rm(m); gc(verbose = FALSE)
  stopifnot(identical(colnames(mat), a$Index))
  logmsg(nm, "counts:", nrow(mat), "genes x", ncol(mat), "cells;",
         "total UMI:", sum(mat))
  obj <- CreateSeuratObject(counts = mat, project = nm,
                            min.cells = 3, min.features = 0)
  obj$cohort  <- nm
  obj$sample  <- a$Sample[match(colnames(obj), a$Index)]
  obj$patient <- a$Patient[match(colnames(obj), a$Index)]
  obj$celltype_original <- a$Cell_type[match(colnames(obj), a$Index)]
  obj$cell_subtype_original <- a$Cell_subtype[match(colnames(obj), a$Index)]
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj
}

objs <- lapply(names(coh), read_cohort)
names(objs) <- names(coh)

# ---- 三、9 大类映射（作者注释为起点；marker 复核见第四节）----
# 映射依据：
#   Cell_type 为作者一级注释；Cell_subtype 区分 B/Plasma 与 Stromal 的
#   EC / 胶质 / 成纤维。作者没有独立 Endothelial/Glial 一级类，故从
#   Stromal cells 的亚型拆出；Pericytes 与 Smooth muscle 无独立大类槽位，
#   归入 Fibroblast（间质）并在 atlas_summary 的 mapping 表里记录。
map_major <- function(ct, sub) {
  out <- rep(NA_character_, length(ct))
  out[ct == "T cells"]          <- "T/NK"
  out[ct == "B cells"]          <- "B"
  out[ct == "B cells" & grepl("Plasma", sub)] <- "Plasma"
  out[ct == "Myeloids"]         <- "Myeloid"
  out[ct == "Mast cells"]       <- "Mast"
  out[ct == "Epithelial cells"] <- "Epithelial"
  out[ct == "Stromal cells"]    <- "Fibroblast"
  out[ct == "Stromal cells" & grepl("EC", sub)] <- "Endothelial"
  out[ct == "Stromal cells" & grepl("glial", sub, ignore.case = TRUE)] <- "Glial"
  out
}
ct_levels <- c("T/NK", "B", "Plasma", "Myeloid", "Mast",
               "Fibroblast", "Endothelial", "Epithelial", "Glial")

mapping_tab <- NULL
for (nm in names(objs)) {
  o <- objs[[nm]]
  o$celltype <- map_major(o$celltype_original, o$cell_subtype_original)
  if (anyNA(o$celltype)) stop("unmapped cell type in ", nm)
  objs[[nm]] <- o
  tab <- as.data.frame(table(cohort = o$cohort, original = o$celltype_original,
                             subtype = o$cell_subtype_original, major = o$celltype))
  mapping_tab <- rbind(mapping_tab, tab)
}
fwrite(mapping_tab, file.path(SC_RES, "celltype_mapping.csv"))
logmsg("cell type mapping written; unmapped = 0")

# ---- 四、合并 + 标准 Seurat 流程 ----
t0 <- Sys.time()
obj <- merge(objs[[1]], y = objs[-1], project = "COAD_scRNA")
rm(objs); gc(verbose = FALSE)
obj <- JoinLayers(obj)
logmsg("merged:", ncol(obj), "cells x", nrow(obj), "genes;",
       "layers:", paste(Layers(obj[["RNA"]]), collapse = ","))

# Seurat 会把含下划线的基因名改成连字符；记录改名清单（本数据仅 15 个克隆名）
gr <- unique(unlist(gene_raw))
gr <- gr[grepl("_", gr)]
if (length(gr)) {
  gmap <- data.frame(original = gr, seurat = gsub("_", "-", gr))
  gmap$present_in_atlas <- gmap$seurat %in% rownames(obj)
  fwrite(gmap, file.path(SC_RES, "gene_name_renamed.csv"))
  logmsg("genes renamed by Seurat (_ -> -):", nrow(gmap))
}

obj <- NormalizeData(obj, normalization.method = "LogNormalize",
                     scale.factor = 10000, verbose = FALSE)
logmsg("NormalizeData done")
obj <- FindVariableFeatures(obj, selection.method = "vst",
                            nfeatures = 2000, verbose = FALSE)
logmsg("FindVariableFeatures:", length(VariableFeatures(obj)), "HVG")
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
logmsg("ScaleData on HVG done")
obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 50, verbose = FALSE)
logmsg("RunPCA done; sdev[1:5]:", paste(round(obj[["pca"]]@stdev[1:5], 2), collapse = ","))

obj <- RunHarmony(obj, group.by.vars = "sample", reduction = "pca",
                  dims.use = 1:50, reduction.save = "harmony",
                  verbose = FALSE)
logmsg("RunHarmony done (group.by = sample)")

obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:50, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.8, random.seed = 42, verbose = FALSE)
logmsg("FindClusters done:", length(levels(obj$seurat_clusters)), "clusters")
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:50,
               seed.use = 42, verbose = FALSE)
logmsg("RunUMAP done; elapsed:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min")

obj$celltype <- factor(obj$celltype, levels = ct_levels)
Idents(obj) <- "celltype"

# ---- 五、marker 复核 ----
markers <- list(
  "T/NK"        = c("CD3D", "CD3E"),
  "B"           = c("MS4A1", "CD79A"),
  "Plasma"      = c("MZB1", "JCHAIN"),
  "Myeloid"     = c("LYZ", "CD68", "CD14"),
  "Mast"        = c("TPSAB1", "CPA3"),
  "Fibroblast"  = c("COL1A1", "DCN"),
  "Endothelial" = c("PECAM1", "VWF"),
  "Epithelial"  = c("EPCAM", "KRT18"),
  "Glial"       = c("PLP1", "S100B")
)
stopifnot(all(unlist(markers) %in% rownames(obj)))

pal <- c("T/NK" = "#3B6FB6", "B" = "#E08A1E", "Plasma" = "#8E6BB5",
         "Myeloid" = "#3F8F5A", "Mast" = "#C94C4C", "Fibroblast" = "#8C5A3C",
         "Endothelial" = "#3AA6A6", "Epithelial" = "#D46BA3", "Glial" = "#6E6E6E")

# 5B：行 = 细胞类型，列 = marker
pB <- DotPlot(obj, features = markers, group.by = "celltype",
              cols = c("grey90", "#B2182B"), dot.scale = 6) +
  scale_y_discrete(limits = rev(ct_levels)) +
  RotatedAxis() +
  labs(x = "Marker gene", y = "Cell type",
       title = "Marker expression across major cell types") +
  theme_pub(9) +
  theme(panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
        plot.title = element_text(size = 11),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
save_fig(pB, "fig5B_dotplot_markers", w = 8.2, h = 4.6, dir = SC_RES)
dp <- pB$data
fwrite(dp, file.path(SC_RES, "fig5B_dotplot_data.csv"))
logmsg("fig5B saved; dotplot rows:", nrow(dp))

# marker 复核表：每个 marker 在 9 类中的最高平均表达是否落在预期类型
# 直接用 data 层（log-normalized）逐类求均值，避免 AverageExpression 的 expm1 回变换
dat_m <- GetAssayData(obj, assay = "RNA", layer = "data")
genes_m <- unlist(markers)
mean_log <- sapply(ct_levels, function(g) {
  Matrix::rowMeans(dat_m[genes_m, obj$celltype == g, drop = FALSE])
})
val <- do.call(rbind, lapply(names(markers), function(ct) {
  do.call(rbind, lapply(markers[[ct]], function(g) {
    v <- mean_log[g, ]
    data.frame(marker = g, expected = ct,
               top_celltype = names(v)[which.max(v)],
               expected_mean_log = unname(v[[ct]]),
               top_mean_log = unname(max(v)),
               pass = names(v)[which.max(v)] == ct)
  }))
}))
fwrite(val, file.path(SC_RES, "fig5B_marker_validation.csv"))
logmsg("marker validation: ", sum(val$pass), "/", nrow(val), " markers peak in expected cell type")

# cluster 与注释一致性
conc <- as.data.frame(table(cluster = obj$seurat_clusters, celltype = obj$celltype))
conc <- conc[conc$Freq > 0, ]
conc$frac_in_cluster <- ave(conc$Freq, conc$cluster, FUN = function(x) x / sum(x))
fwrite(conc, file.path(SC_RES, "cluster_celltype_concordance.csv"))

# ---- 六、Fig 5A：9 大类 UMAP ----
n_samp <- length(unique(obj$sample))
pA <- DimPlot(obj, group.by = "celltype", cols = pal, pt.size = 0.1,
              label = FALSE, repel = FALSE) +
  labs(title = sprintf("COAD scRNA-seq atlas: %s cells from %d tumor samples",
                       format(ncol(obj), big.mark = ","), n_samp),
       colour = "Cell type") +
  theme_pub(10) +
  theme(legend.position = "right",
        axis.text = element_blank(), axis.ticks = element_blank(),
        axis.line = element_blank(),
        plot.title = element_text(size = 11),
        legend.key.size = unit(0.45, "cm")) +
  guides(colour = guide_legend(override.aes = list(size = 3)))
save_fig(pA, "fig5A_umap_major", w = 8.6, h = 6.0, dir = SC_RES)
umap_df <- as.data.frame(Embeddings(obj, "umap"))
colnames(umap_df) <- c("UMAP_1", "UMAP_2")
umap_df$cell <- rownames(umap_df)
umap_df <- cbind(umap_df, obj@meta.data[umap_df$cell,
                                        c("cohort", "sample", "patient", "celltype", "seurat_clusters")])
fwrite(umap_df, file.path(SC_RES, "fig5A_umap_coordinates.csv"))
logmsg("fig5A saved")

# ---- 七、Fig 5C：每样本细胞类型比例 ----
md <- obj@meta.data
prop <- as.data.frame(table(sample = md$sample, celltype = md$celltype))
names(prop)[3] <- "n"
smeta <- unique(md[, c("sample", "patient", "cohort")])
prop <- merge(prop, smeta, by = "sample", all.x = TRUE)
prop$proportion <- ave(prop$n, prop$sample, FUN = function(x) x / sum(x))
prop$celltype <- factor(prop$celltype, levels = ct_levels)
samp_order <- unique(md[, c("cohort", "patient", "sample")])
samp_order$cohort <- factor(samp_order$cohort, levels = c("SMC", "KUL"))
samp_order <- samp_order[order(samp_order$cohort, samp_order$patient), ]
prop$sample <- factor(prop$sample, levels = samp_order$sample)

pC <- ggplot(prop, aes(x = sample, y = proportion, fill = celltype)) +
  geom_col(width = 0.85) +
  scale_fill_manual(values = pal, breaks = ct_levels, drop = FALSE) +
  scale_y_continuous(labels = function(x) paste0(round(x * 100), "%"),
                     expand = expansion(mult = c(0, 0.01))) +
  labs(x = "Tumor sample", y = "Proportion of cells", fill = "Cell type",
       title = sprintf("Cell type composition across %d tumor samples", n_samp)) +
  theme_pub(9) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
        plot.title = element_text(size = 11),
        legend.key.size = unit(0.4, "cm"))
save_fig(pC, "fig5C_proportion", w = 10.5, h = 4.8, dir = SC_RES)
fwrite(prop[order(prop$sample, prop$celltype), ],
       file.path(SC_RES, "fig5C_proportion_data.csv"))
logmsg("fig5C saved")

# ---- 八、统计表 ----
summ <- do.call(rbind, lapply(c(names(coh), "TOTAL"), function(k) {
  if (k == "TOTAL") {
    sub <- md
    lab <- "TOTAL"
    src <- "GSE132465 + GSE144735"
  } else {
    sub <- md[md$cohort == k, ]
    lab <- k
    src <- coh[[k]]$label
  }
  counts <- as.data.frame(table(factor(sub$celltype, levels = ct_levels)))
  names(counts) <- c("celltype", "n")
  wide <- as.data.frame(t(setNames(counts$n, counts$celltype)))
  data.frame(cohort = lab, source = src,
             n_samples = length(unique(sub$sample)),
             n_patients = length(unique(sub$patient)),
             n_cells = nrow(sub),
             wide, check.names = FALSE)
}))
fwrite(summ, file.path(SC_RES, "atlas_summary.csv"))
print(summ)

fig_cs <- data.frame(
  figure = c("fig5A_umap_major", "fig5B_dotplot_markers", "fig5C_proportion"),
  n_cells = c(ncol(obj), ncol(obj), nrow(md)),
  n_samples = c(n_samp, n_samp, n_samp),
  cell_types = c(length(ct_levels), length(ct_levels), length(ct_levels)),
  note = c("all tumor cells in atlas", "all tumor cells in atlas",
           "all tumor cells, stacked by sample"))
fwrite(fig_cs, file.path(SC_RES, "figure_cells_samples_5ABC.csv"))

qc <- do.call(rbind, lapply(split(md, md$sample), function(x) {
  data.frame(cohort = x$cohort[1], patient = x$patient[1], sample = x$sample[1],
             n_cells = nrow(x),
             median_nCount = median(x$nCount_RNA),
             median_nFeature = median(x$nFeature_RNA),
             median_percent_mt = round(median(x$percent.mt), 2))
}))
fwrite(qc, file.path(SC_RES, "sample_qc.csv"))

# ---- 九、保存中间对象（供 10_scRNA_02 做 CNV）----
obj@misc$params <- list(
  normalization = "LogNormalize scale.factor=10000",
  hvg = 2000, scale_features = "HVG", pca_dims = 50,
  integration = "Harmony group.by=sample dims=1:50",
  neighbors_dims = "1:50", cluster_resolution = 0.8,
  umap = "RunUMAP on harmony dims=1:50",
  cohorts = c("GSE132465 (SMC)", "GSE144735 (KUL3)"),
  cells = ncol(obj), samples = n_samp
)
qs_save(obj, file.path(PROC, "scrna_atlas_precnv.qs2"), nthreads = 8)
logmsg("saved data/processed/scrna_atlas_precnv.qs2")
logmsg("DONE; total cells:", ncol(obj), "samples:", n_samp)
