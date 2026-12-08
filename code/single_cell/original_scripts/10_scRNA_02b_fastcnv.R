# =============================================================================
# 10_scRNA_02b_fastcnv.R —— 上皮细胞 fastCNV（inferCNV 超时时的替代路径）
# 用途：与 02a 完全相同的输入/参考细胞，改用 fastCNV::CNVAnalysis() 逐细胞打分
#       （不做 prepareCounts 的细胞聚合），输出同结构的 scrna_cnv_result.rds。
# 输入：data/processed/scrna_atlas_precnv.qs2
# 输出：data/processed/scrna_cnv_result.rds
#       logs/10_scRNA_02b_fastcnv.log
# 口径：referenceVar="cnv_ref", referenceLabel="Reference"；
#       windowSize=150, windowStep=10, topNGenes=7000, thresholdPercentile=0.01。
# 注意：fastCNV 的 genomicScores 中性值为 0（inferCNV 为 1），
#       故 score = colMeans(abs(genomicScores))；两套分数不可直接套同一阈值。
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
  library(Matrix)
  library(data.table)
  library(fastCNV)
})

PROJ <- "d:/AAA生信课程/论文复现/016"
setwd(PROJ)
source("scripts/00_common.R")

SC_RES <- file.path(RES, "05_scRNA")
PROC   <- file.path(DATA, "processed")
dir.create(SC_RES, showWarnings = FALSE, recursive = TRUE)

LOG <- file.path(LOGS, "10_scRNA_02b_fastcnv.log")
sink(LOG, split = TRUE)
on.exit(sink(), add = TRUE)
logmsg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "-", ..., "\n")

logmsg("START 10_scRNA_02b_fastcnv.R")
t_start <- Sys.time()
set.seed(42)

obj <- qs_read(file.path(PROC, "scrna_atlas_precnv.qs2"), nthreads = 8)
obj <- JoinLayers(obj)
epi_cells <- sort(colnames(obj)[obj$celltype == "Epithelial"])
b_cells   <- sort(colnames(obj)[obj$celltype == "B"])
t_cells   <- sort(colnames(obj)[obj$celltype == "T/NK"])
set.seed(42)
ref_cells <- c(sample(b_cells, 250), sample(t_cells, 250))
cells <- c(epi_cells, ref_cells)
sub <- subset(obj, cells = cells)
sub <- JoinLayers(sub)
rm(obj); gc(verbose = FALSE)
sub$cnv_ref <- ifelse(sub$celltype == "Epithelial", "Epithelial", "Reference")
logmsg("subset:", ncol(sub), "cells (epithelial", length(epi_cells), ", reference", length(ref_cells), ")")

sub <- fastCNV::CNVAnalysis(
  object                = sub,
  referenceVar          = "cnv_ref",
  referenceLabel        = "Reference",
  pooledReference       = TRUE,
  scaleOnReferenceLabel = TRUE,
  assay                 = "RNA",
  thresholdPercentile   = 0.01,
  windowSize            = 150,
  windowStep            = 10,
  topNGenes             = 7000
)
logmsg("CNVAnalysis done; assays:", paste(Assays(sub), collapse = ","))

gs <- GetAssayData(sub, assay = "genomicScores", layer = "data")
gs <- as.matrix(gs)
logmsg("genomicScores:", nrow(gs), "windows x", ncol(gs), "cells")

epi_in <- intersect(epi_cells, colnames(gs))
gs_epi <- gs[, epi_in, drop = FALSE]
score <- colMeans(abs(gs_epi))     # fastCNV 中性值 = 0

# 按染色体整理窗口（窗口名若可解析则按 chr 排序分箱，否则按顺序降采样）
rn <- rownames(gs_epi)
chr_parse <- sub("^(chr[0-9XYM]+).*$", "\\1", rn)
chr_ok <- grepl("^chr([0-9]+|[XYM])$", chr_parse)
if (all(chr_ok)) {
  chr_levels <- paste0("chr", c(1:22))
  keep <- chr_parse %in% chr_levels
  gs_epi <- gs_epi[keep, , drop = FALSE]
  chr_parse <- chr_parse[keep]
  o <- order(factor(chr_parse, levels = chr_levels), as.numeric(sub("^.*?([0-9]+).*$", "\\1", rownames(gs_epi))))
  gs_epi <- gs_epi[o, , drop = FALSE]
  chr_parse <- chr_parse[o]
  bin_rows <- list(); bin_chr <- character(0)
  for (ch in chr_levels) {
    idx <- which(chr_parse == ch)
    if (length(idx) == 0) next
    nb <- min(40, max(1, floor(length(idx) / 10)))
    grp <- cut(seq_along(idx), breaks = nb, labels = FALSE)
    for (b in unique(grp)) {
      ii <- idx[grp == b]
      bin_rows[[length(bin_rows) + 1]] <- if (length(ii) == 1) gs_epi[ii, ] else colMeans(gs_epi[ii, , drop = FALSE])
      bin_chr <- c(bin_chr, ch)
    }
  }
  bmat <- do.call(rbind, bin_rows)
  rownames(bmat) <- sprintf("%s_bin%03d", bin_chr, ave(seq_along(bin_chr), bin_chr, FUN = seq_along))
} else {
  # 无法解析染色体：仅按窗口顺序等间隔降采样到 <= 800 行
  nr <- nrow(gs_epi)
  step <- max(1, ceiling(nr / 800))
  idx <- seq(1, nr, by = step)
  bmat <- gs_epi[idx, , drop = FALSE]
  bin_chr <- rep("genome", nrow(bmat))
  logmsg("window names not chromosome-coded; used index downsampling")
}
logmsg("binned matrix:", nrow(bmat), "x", ncol(bmat))

meta <- data.frame(
  cell = colnames(gs_epi),
  sample = sub$sample[match(colnames(gs_epi), colnames(sub))],
  patient = sub$patient[match(colnames(gs_epi), colnames(sub))],
  cohort = sub$cohort[match(colnames(gs_epi), colnames(sub))],
  cnv_score = as.numeric(score[colnames(gs_epi)]),
  stringsAsFactors = FALSE
)
ord <- order(meta$cohort, meta$sample, meta$cnv_score)
meta <- meta[ord, ]
bmat <- bmat[, meta$cell, drop = FALSE]

res <- list(
  mat = bmat,
  chr = bin_chr,
  meta = meta,
  method = "fastCNV",
  params = list(windowSize = 150, windowStep = 10, topNGenes = 7000,
                thresholdPercentile = 0.01, neutral = 0,
                n_epithelial = length(epi_in), n_reference = length(ref_cells),
                reference = "250 B + 250 T/NK (seed 42)",
                runtime_min = as.numeric(difftime(Sys.time(), t_start, units = "mins")))
)
saveRDS(res, file.path(PROC, "scrna_cnv_result.rds"))
logmsg("saved data/processed/scrna_cnv_result.rds; DONE")
