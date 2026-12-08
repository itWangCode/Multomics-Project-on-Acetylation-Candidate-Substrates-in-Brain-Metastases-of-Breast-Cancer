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
ref_cells <- c(sample(b_cells, min(250L, length(b_cells))), sample(t_cells, min(250L, length(t_cells))))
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

ref_in <- intersect(ref_cells, colnames(gs))
if (length(ref_in) < 50) stop("At least 50 non-malignant CNV reference cells are required")
reference_scores <- Matrix::colMeans(abs(gs[, ref_in, drop = FALSE] - 0))
reference_threshold <- unname(quantile(reference_scores, 0.99, na.rm = TRUE))
fwrite(data.frame(cell = ref_in, cnv_score = as.numeric(reference_scores)),
       file.path(SC_RES, "cnv_reference_scores.csv"))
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
    grp <- if (nb == 1L) rep(1L, length(idx)) else cut(seq_along(idx), breaks = nb, labels = FALSE)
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
  reference_scores = reference_scores,
  params = list(reference_threshold = reference_threshold,
                threshold_rule = "99th percentile of non-malignant reference CNV scores; exploratory", windowSize = 150, windowStep = 10, topNGenes = 7000,
                thresholdPercentile = 0.01, neutral = 0,
                n_epithelial = length(epi_in), n_reference = length(ref_cells),
                reference = "250 B + 250 T/NK (seed 42)",
                runtime_min = as.numeric(difftime(Sys.time(), t_start, units = "mins")))
)
saveRDS(res, file.path(PROC, "scrna_cnv_result.rds"))
logmsg("saved data/processed/scrna_cnv_result.rds; DONE")
