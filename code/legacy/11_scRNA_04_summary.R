# =============================================================================
# 11_scRNA_04_summary.R —— Fig 5E-5P 汇总表与簇-样本一致性检查
# 用途：汇总每张图用到的细胞数 / 簇（组）数 / 通路数 / L-R 对数，并检查
#       恶性上皮各簇是否由单个样本主导（无 Harmony 的已知风险）。
# 输入：results/05_scRNA/fig5E_* fig5F_* fig5G_* fig5H_* fig5I_* fig5J_*
#       fig5K_* fig5L_* fig5N_* fig5O_* 等 CSV
#       data/processed/scrna_malignant.qs2
# 输出：results/05_scRNA/fig5E_P_summary.csv
#       results/05_scRNA/fig5E_cluster_sample_concordance.csv
#       logs/11_scRNA_04_summary.log
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(qs2)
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
LOG <- file.path(LOGS, "11_scRNA_04_summary.log")
sink(LOG, split = TRUE)
on.exit(sink(), add = TRUE)
logmsg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "-", ..., "\n")

logmsg("START 11_scRNA_04_summary.R")

rd <- function(f) {
  p <- file.path(SC_RES, f)
  if (file.exists(p)) fread(p) else NULL
}
crit <- rd("fig5E_malignant_criteria.csv")
clst <- rd("fig5E_cluster_cellstate.csv")
bub <- rd("fig5F_aiscore_cluster_summary.csv")
mye_ann <- rd("fig5I_myeloid_cluster_annotation.csv")
cc_status <- rd("fig5G_P_cellchat_status.csv")
dfh <- rd("fig5H_lr_differential.csv")
dfp <- rd("fig5H_lr_bubble_data.csv")
mk_contrib <- rd("fig5L_MK_contribution.csv")
spp1_contrib <- rd("fig5O_SPP1_contribution.csv")

getv <- function(d, item) {
  if (is.null(d)) return(NA)
  v <- d$value[d$item == item]
  if (length(v) == 0) NA else as.numeric(v[1])
}
n_mal <- getv(crit, "malignant_cells_final")
n_epi <- getv(crit, "epithelial_cells_total")
n_cl <- if (is.null(clst)) NA else length(unique(clst$cluster))

# CellChat 细胞数取自 status 表 detail 字段
cc_cells <- NA
cc_groups <- NA
cc_pathways <- NA
if (!is.null(cc_status)) {
  d <- cc_status$detail[cc_status$step == "cellchat_run"]
  if (length(d)) {
    cc_cells <- as.numeric(sub(".*cells=([0-9]+).*", "\\1", d[1]))
    cc_groups <- as.numeric(sub(".*groups=([0-9]+).*", "\\1", d[1]))
    cc_pathways <- as.numeric(sub(".*pathways=([0-9]+).*", "\\1", d[1]))
  }
}

mye_cl <- if (is.null(mye_ann)) NA else nrow(mye_ann)
mye_sub <- if (is.null(mye_ann)) NA else length(unique(mye_ann$subtype_label))
dplot_j <- rd("fig5J_myeloid_marker_dotplot_data.csv")
n_markers <- if (is.null(dplot_j)) NA else length(unique(dplot_j$features.plot))

mk_pairs <- if (is.null(mk_contrib)) NA else nrow(mk_contrib)
spp1_pairs <- if (is.null(spp1_contrib)) NA else nrow(spp1_contrib)
h_pairs <- if (is.null(dfp)) NA else nrow(dfp)

figs <- data.frame(
  figure = c("fig5E_umap_malignant", "fig5F_bubble_aiscore",
             "fig5G_interaction_heatmap", "fig5H_lr_bubble",
             "fig5I_umap_myeloid", "fig5J_dotplot_myeloid",
             "fig5K_MK_heatmap", "fig5L_MK_contribution",
             "fig5M_MDK_NCL_network", "fig5N_SPP1_heatmap",
             "fig5O_SPP1_contribution", "fig5P_SPP1_CD44_network"),
  description = c(
    "UMAP of malignant epithelial cells coloured by re-clustering",
    "Bubble plot: cluster x 5 scoring methods (size = % cells > median, colour = mean z)",
    "CellChat interaction strength heatmap across 10 cell states",
    "Differential L-R pairs from Epi_AIScoreH vs Epi_AIScoreL to Myeloid",
    "UMAP of re-clustered myeloid cells coloured by Data S12 subtype",
    "Dot plot of Data S12 subtype marker genes",
    "MK pathway centrality heatmap (outgoing/incoming)",
    "MK pathway L-R contribution bar plot",
    "MDK-NCL circle network",
    "SPP1 pathway centrality heatmap (outgoing/incoming)",
    "SPP1 pathway L-R contribution bar plot",
    "SPP1-CD44 circle network"),
  n_cells = c(n_mal, n_mal, cc_cells, cc_cells, if (is.null(mye_ann)) NA else sum(mye_ann$n_cells), if (is.null(mye_ann)) NA else sum(mye_ann$n_cells),
              cc_cells, cc_cells, cc_cells, cc_cells, cc_cells, cc_cells),
  n_groups = c(n_cl, n_cl, cc_groups, 2, mye_cl, mye_sub,
               cc_groups, cc_groups, cc_groups, cc_groups, cc_groups, cc_groups),
  n_pathways_or_sets = c(NA, 5, cc_pathways, length(unique(dfp$pathway_grp)),
                         NA, n_markers, 1, 1, 1, 1, 1, 1),
  n_lr_pairs = c(NA, NA, NA, h_pairs, NA, NA,
                 mk_pairs, mk_pairs, 1, spp1_pairs, spp1_pairs, 1),
  stringsAsFactors = FALSE
)
figs$pdf <- file.path(SC_RES, paste0(figs$figure, ".pdf"))
figs$png <- file.path(SC_RES, paste0(figs$figure, ".png"))
figs$pdf_exists <- file.exists(figs$pdf)
figs$png_exists <- file.exists(figs$png)
fwrite(figs, file.path(SC_RES, "fig5E_P_summary.csv"))
print(figs[, c("figure", "n_cells", "n_groups", "n_pathways_or_sets",
               "n_lr_pairs", "pdf_exists", "png_exists")])

# ---- 簇-样本一致性（无 Harmony 再聚类的风险检查）----
mal <- qs_read(file.path(DATA, "processed/scrna_malignant.qs2"), nthreads = 8)
md <- mal$seurat@meta.data
tab <- table(md$malig_cluster, md$sample)
max_frac <- apply(tab, 1, function(v) max(v) / sum(v))
dom_sample <- colnames(tab)[apply(tab, 1, which.max)]
conc <- data.frame(cluster = rownames(tab), n_cells = as.integer(rowSums(tab)),
                   dominant_sample = dom_sample,
                   dominant_fraction = round(max_frac, 3))
fwrite(conc, file.path(SC_RES, "fig5E_cluster_sample_concordance.csv"))
logmsg("clusters with dominant sample fraction > 0.5:",
       sum(max_frac > 0.5), "/", nrow(tab))
print(conc)

logmsg("DONE")
