# =============================================================================
# 10_scRNA_02a_infercnv_run.R —— 上皮细胞 inferCNV（Fig 5D 数据来源）
# 用途：从 scrna_atlas_precnv.qs2 取出肿瘤上皮细胞，以 500 个 B/T 细胞为参考，
#       按基因组位置推断 CNV，输出逐细胞 CNV 分数与可直接出图的压缩矩阵。
# 输入：data/processed/scrna_atlas_precnv.qs2
#       inputs 之外的基因位置文件：011 项目的 gene_order_hg38.txt（只读引用）
# 输出：data/processed/scrna_infercnv/（inferCNV 原始输出与输入文件）
#       data/processed/scrna_cnv_result.rds（list: mat/chr/meta/method/params）
#       logs/10_scRNA_02a_infercnv.log
# 参数：cutoff=0.1（10x）、min_cells_per_gene=3、cluster_by_groups=TRUE、
#       HMM=FALSE、analysis_mode="samples"、up_to_step=15、num_threads=8。
#       参考细胞按 B 250 + T/NK 250 分层抽取（set.seed(42)）。
# 说明：若本脚本超过 30 分钟未完成，改跑 10_scRNA_02b_fastcnv.R（见交付说明）。
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
  library(Matrix)
  library(data.table)
  library(infercnv)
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
OUTDIR <- file.path(PROC, "scrna_infercnv")
dir.create(SC_RES, showWarnings = FALSE, recursive = TRUE)
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

LOG <- file.path(LOGS, "10_scRNA_02a_infercnv.log")
sink(LOG, split = TRUE)
on.exit(sink(), add = TRUE)
logmsg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "-", ..., "\n")

logmsg("START 10_scRNA_02a_infercnv_run.R")
t_start <- Sys.time()
set.seed(42)

GO_FILE <- Sys.getenv("GENE_ORDER_HG38", file.path(INPUT, "resources", "gene_order_hg38.txt"))
stopifnot(file.exists(GO_FILE))

# ---- 一、取上皮细胞与参考细胞 ----
obj <- qs_read(file.path(PROC, "scrna_atlas_precnv.qs2"), nthreads = 8)
obj <- JoinLayers(obj)
logmsg("atlas loaded:", ncol(obj), "cells")

epi_cells <- sort(colnames(obj)[obj$celltype == "Epithelial"])
b_cells   <- sort(colnames(obj)[obj$celltype == "B"])
t_cells   <- sort(colnames(obj)[obj$celltype == "T/NK"])
set.seed(42)
ref_cells <- c(sample(b_cells, min(250L, length(b_cells))), sample(t_cells, min(250L, length(t_cells))))
cells <- c(epi_cells, ref_cells)
logmsg("epithelial:", length(epi_cells), " reference B/T:", length(ref_cells),
       " (B", length(b_cells), ", T/NK", length(t_cells), ")")

sub <- subset(obj, cells = cells)
sub <- JoinLayers(sub)
rm(obj); gc(verbose = FALSE)
logmsg("subset:", ncol(sub), "cells; epithelial samples:",
       length(unique(sub$sample[sub$celltype == "Epithelial"])))

# ---- 二、写 inferCNV 输入（注释 + 基因位置）----
ann <- data.frame(
  cell  = colnames(sub),
  group = ifelse(sub$celltype == "Epithelial",
                 paste0("malignant_", sub$sample), "Reference"),
  stringsAsFactors = FALSE
)
counts <- LayerData(sub, assay = "RNA", layer = "counts")
stopifnot(identical(colnames(counts), ann$cell))

go <- fread(GO_FILE, header = FALSE, data.table = FALSE)
names(go) <- c("gene", "chr", "start", "end")
go <- go[go$gene %in% rownames(counts), ]
logmsg("gene order rows used:", nrow(go), " of", nrow(counts), "matrix genes")

fwrite(ann, file.path(OUTDIR, "annotations.txt"),
       sep = "\t", col.names = FALSE, quote = FALSE)
fwrite(go, file.path(OUTDIR, "gene_order_hg38.txt"),
       sep = "\t", col.names = FALSE, quote = FALSE)

# ---- 三、跑 inferCNV ----
icnv <- CreateInfercnvObject(
  raw_counts_matrix = counts,
  annotations_file  = file.path(OUTDIR, "annotations.txt"),
  gene_order_file   = file.path(OUTDIR, "gene_order_hg38.txt"),
  ref_group_names   = "Reference",
  delim             = "\t"
)
rm(counts); gc(verbose = FALSE)

icnv <- infercnv::run(
  icnv,
  out_dir            = OUTDIR,
  cutoff             = 0.1,        # 10x 液滴法
  min_cells_per_gene = 3,
  cluster_by_groups  = TRUE,
  denoise            = FALSE,
  HMM                = FALSE,
  analysis_mode      = "samples",
  up_to_step         = 15,         # 停在 preliminary（连续残差矩阵）
  no_prelim_plot     = TRUE,       # 自绘热图，跳过 inferCNV 自带大图
  write_expr_matrix  = FALSE,
  save_rds           = FALSE,
  plot_steps         = FALSE,
  num_threads        = 8
)
logmsg("inferCNV run finished; elapsed:",
       round(difftime(Sys.time(), t_start, units = "mins"), 1), "min")

# ---- 四、提取残差矩阵、算逐细胞 CNV 分数 ----
ed <- icnv@expr.data
if (is.null(dim(ed))) stop("inferCNV expr.data not found")
logmsg("expr.data:", nrow(ed), "genes x", ncol(ed), "cells")

ref_in <- intersect(ref_cells, colnames(ed))
if (length(ref_in) < 50) stop("At least 50 non-malignant CNV reference cells are required")
reference_scores <- Matrix::colMeans(abs(ed[, ref_in, drop = FALSE] - 1))
reference_threshold <- unname(quantile(reference_scores, 0.99, na.rm = TRUE))
fwrite(data.frame(cell = ref_in, cnv_score = as.numeric(reference_scores)),
       file.path(SC_RES, "cnv_reference_scores.csv"))
epi_in <- intersect(epi_cells, colnames(ed))
ed_epi <- ed[, epi_in, drop = FALSE]
score <- Matrix::colMeans(abs(ed_epi - 1))   # inferCNV 中性值 = 1

# ---- 五、按染色体分箱，压缩成可渲染矩阵 ----
chr_levels <- paste0("chr", c(1:22))
go_use <- go[go$gene %in% rownames(ed_epi), ]
go_use$chr <- factor(go_use$chr, levels = chr_levels)
go_use <- go_use[!is.na(go_use$chr), ]
go_use <- go_use[order(go_use$chr, go_use$start), ]

bin_rows <- list(); bin_chr <- character(0)
for (ch in chr_levels) {
  g <- go_use$gene[go_use$chr == ch]
  if (length(g) == 0) next
  nb <- min(40, max(1, floor(length(g) / 20)))
  idx <- if (nb == 1L) rep(1L, length(g)) else cut(seq_along(g), breaks = nb, labels = FALSE)
  for (b in unique(idx)) {
    gg <- g[idx == b]
    if (length(gg) == 1) {
      bin_rows[[length(bin_rows) + 1]] <- ed_epi[gg, , drop = FALSE]
    } else {
      bin_rows[[length(bin_rows) + 1]] <- Matrix::colMeans(ed_epi[gg, , drop = FALSE])
    }
    bin_chr <- c(bin_chr, ch)
  }
}
bmat <- do.call(rbind, bin_rows)
rownames(bmat) <- sprintf("%s_bin%03d", bin_chr, ave(seq_along(bin_chr), bin_chr, FUN = seq_along))
logmsg("binned matrix:", nrow(bmat), "bins x", ncol(bmat), "cells")

meta <- data.frame(
  cell = colnames(ed_epi),
  sample = sub$sample[match(colnames(ed_epi), colnames(sub))],
  patient = sub$patient[match(colnames(ed_epi), colnames(sub))],
  cohort = sub$cohort[match(colnames(ed_epi), colnames(sub))],
  cnv_score = as.numeric(score[colnames(ed_epi)]),
  stringsAsFactors = FALSE
)
ord <- order(meta$cohort, meta$sample, meta$cnv_score)
meta <- meta[ord, ]
bmat <- bmat[, meta$cell, drop = FALSE]

res <- list(
  mat = bmat,
  chr = bin_chr,
  meta = meta,
  method = "infercnv",
  reference_scores = reference_scores,
  params = list(reference_threshold = reference_threshold,
                threshold_rule = "99th percentile of non-malignant reference CNV scores; exploratory", cutoff = 0.1, min_cells_per_gene = 3, HMM = FALSE,
                up_to_step = 15, analysis_mode = "samples",
                n_epithelial = length(epi_in), n_reference = length(ref_cells),
                reference = "250 B + 250 T/NK (seed 42)",
                gene_order = GO_FILE,
                runtime_min = as.numeric(difftime(Sys.time(), t_start, units = "mins")))
)
saveRDS(res, file.path(PROC, "scrna_cnv_result.rds"))
logmsg("saved data/processed/scrna_cnv_result.rds; DONE")
