# =============================================================================
# 25_ST_enrichment.R —— Fig 6I：共定位区域的通路富集
# 用途：在每张切片中比较「Epi_AIScoreH 与 Macro_SPP1 双高」spot 与其余 spot 的
#       表达差异，对上调基因做 Reactome 富集，复现原文四切片的条形图。
# 输入：data/processed/st_objects.qs2（4 个 Seurat 空间对象，含 Epi_AIScoreH /
#       Macro_SPP1 / coloc_class 元数据）
# 输出：results/06_ST/fig6I_reactome.pdf/png、reactome_coloc.csv
# 依赖包：Seurat、ReactomePA、clusterProfiler、org.Hs.eg.db、patchwork
# 关键口径：DE 用 Seurat::FindMarkers（wilcox，logfc.threshold=0.25）；
#           富集用 enrichPathway（BH 校正），每张切片取前 10 条通路。
# =============================================================================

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
suppressPackageStartupMessages({
  library(qs2); library(Seurat); library(Matrix); library(ReactomePA); library(clusterProfiler)
  library(org.Hs.eg.db); library(patchwork)
})

OUT <- file.path(RES, "06_ST"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
objs <- qs_read(file.path(DATA, "processed", "st_objects.qs2"))
cat("objects:", length(objs), " names:", paste(names(objs), collapse = ", "), "\n")

res_list <- list(); plots <- list()
for (nm in names(objs)) {
  o <- objs[[nm]]
  md <- o@meta.data
  grp_col <- if ("coloc_class" %in% names(md)) "coloc_class" else NA
  if (is.na(grp_col)) { message("no coloc_class in ", nm); next }
  md$grp <- ifelse(grepl("Both", md[[grp_col]], ignore.case = TRUE), "Both", "Other")
  if (sum(md$grp == "Both") < 20) next
  o$grp <- md$grp
  Idents(o) <- "grp"
  DefaultAssay(o) <- "Spatial"
  o <- NormalizeData(o, assay = "Spatial", verbose = FALSE)
  de <- tryCatch(FindMarkers(o, assay = "Spatial", ident.1 = "Both", ident.2 = "Other",
                             logfc.threshold = 0.25, min.pct = 0.1, verbose = FALSE),
                 error = function(e) NULL)
  if (is.null(de) || nrow(de) == 0) next
  de$gene <- rownames(de)
  # Remove the genes defining the high/high spots to reduce tautological enrichment.
  defining <- unique(c(fread(file.path(INPUT,"derived","DataS8.csv"))$Substrate,
                       "SPP1","CD68","CD14","APOE","C1QA","C1QB","C1QC"))
  up <- setdiff(de$gene[de$p_val_adj < 0.05 & de$avg_log2FC > 0], defining)
  if (length(up) < 5) { message("Insufficient FDR-significant upregulated genes: ", nm); next }
  eg <- tryCatch(bitr(up, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db),
                 error = function(e) NULL)
  if (is.null(eg) || nrow(eg) == 0) next
  bg <- bitr(rownames(o)[Matrix::rowSums(GetAssayData(o, assay = "Spatial", layer = "counts") > 0) >= 0.1 * ncol(o)],
             fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  rp <- tryCatch(enrichPathway(eg$ENTREZID, universe = unique(bg$ENTREZID[!bg$SYMBOL %in% defining]), organism = "human", pvalueCutoff = 1,
                               qvalueCutoff = 1, readable = TRUE), error = function(e) NULL)
  if (is.null(rp)) next
  df <- as.data.frame(rp)
  df <- df[is.finite(df$p.adjust) & df$p.adjust < 0.05, , drop = FALSE]
  if (!nrow(df)) next
  df <- head(df[order(df$p.adjust), , drop = FALSE], 10)
  df$sample <- nm
  res_list[[nm]] <- df[, c("sample","Description","p.adjust","Count")]

  df$Description <- factor(df$Description, levels = rev(df$Description))
  plots[[nm]] <- ggplot(df, aes(x = Count, y = Description, fill = p.adjust)) +
    geom_col() + scale_fill_gradient(low = "#D7301F", high = "#FDD49E", name = "p.adjust") +
    labs(x = "Count", y = NULL, title = nm) + theme_pub(8) +
    theme(plot.title = element_text(size = 8))
}
res <- rbindlist(res_list, fill = TRUE)
fwrite(res, file.path(OUT, "reactome_coloc.csv"))
if (length(plots) > 0) {
  p <- wrap_plots(plots, nrow = 1)
  save_fig(p, "fig6I_reactome", w = 4 * length(plots), h = 4.6, dir = OUT)
}
cat("Fig6I done; samples:", length(plots), "\n")
