#!/usr/bin/env Rscript
# 23_ST_signatures.R
# Spot-level signature scores for Epi_AIScoreH (110 acetylation substrates,
# DataS8) and Macro_SPP1 (SPP1+ macrophage markers), with the scRNA-seq
# reference used to (i) verify cell-type specificity and (ii) drop genes that
# are not detectable in the matching reference compartment (>=10% of cells).
# Scores are Seurat AddModuleScore values on log-normalised Spatial data
# (centred scale, matching the score range of the published Fig. 6E-H).
# Inputs : data/processed/st_objects.qs2
#          data/processed/scrna_atlas.qs2 (or scrna_atlas_precnv.qs2 fallback)
#          inputs/derived/DataS8.csv
# Outputs: results/06_ST/spot_scores.csv
#          results/06_ST/signature_reference_check.csv
#          results/06_ST/signature_genes_used.csv
#          data/processed/st_signatures.qs2

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(qs2)
  library(data.table)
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
root <- PROJ
out_res <- file.path(RES, "06_ST")
dir.create(out_res, recursive = TRUE, showWarnings = FALSE)

# ---- signature gene sets -------------------------------------------------
s8 <- read.csv(file.path(INPUT, "derived", "DataS8.csv"),
               stringsAsFactors = FALSE)
ais_genes <- unique(s8$Substrate)
warning("Legacy Epi_AIScoreH keys denote a 110-substrate expression MODULE, not the 15-gene Cox AIScore. Seven macrophage genes are not specific proof of SPP1+ macrophage abundance.")
stopifnot(length(ais_genes) == 110)

macro_genes <- c("SPP1", "CD68", "CD14", "APOE", "C1QA", "C1QB", "C1QC")

# ---- scRNA reference -----------------------------------------------------
ref_file <- file.path(PROJ, "data", "single_cell", "coad", "processed", "scrna_atlas.qs2")
ref_note <- "scrna_atlas.qs2"
if (!file.exists(ref_file)) {
  ref_file <- file.path(PROJ, "data", "single_cell", "coad", "processed", "scrna_atlas_precnv.qs2")
  ref_note <- "scrna_atlas_precnv.qs2 (atlas without CNV score; same annotation)"
}
if (!file.exists(ref_file)) {
  stop("No scRNA reference object found (scrna_atlas.qs2 / scrna_atlas_precnv.qs2). ",
       "Run after the scRNA atlas agent finishes, or adapt to the GSE132465 fallback.")
}
message("Reference: ", ref_note)
ref <- qs_read(ref_file, nthreads = 8)
if (is.list(ref) && !inherits(ref, "Seurat")) ref <- ref$seurat
stopifnot(inherits(ref, "Seurat"))

md <- ref@meta.data
stopifnot("celltype" %in% colnames(md))
if (!"cell_subtype_original" %in% colnames(md)) md$cell_subtype_original <- NA

epi_idx <- which(md$celltype == "Epithelial")
spp1_idx <- which(md$celltype == "Myeloid" &
                    grepl("SPP1", md$cell_subtype_original, ignore.case = TRUE))
if (length(spp1_idx) < 50) {
  warning("Few/no SPP1+ myeloid cells annotated; using all Myeloid cells for the macrophage check")
  spp1_idx <- which(md$celltype == "Myeloid")
}
other_mye_idx <- setdiff(which(md$celltype == "Myeloid"), spp1_idx)
message(sprintf("Reference cells: %d total; %d epithelial; %d SPP1+ myeloid; %d other myeloid",
                ncol(ref), length(epi_idx), length(spp1_idx), length(other_mye_idx)))

cnt <- GetAssayData(ref, assay = "RNA", layer = "counts")
genes_chk <- unique(c(ais_genes, macro_genes))
genes_chk <- intersect(genes_chk, rownames(cnt))

det_rate <- function(genes, cells) {
  if (length(cells) == 0) return(setNames(rep(NA_real_, length(genes)), genes))
  sub <- cnt[genes, cells, drop = FALSE]
  Matrix::rowMeans(sub > 0)
}
det_epi <- det_rate(genes_chk, epi_idx)
det_epi_other <- det_rate(genes_chk, setdiff(seq_len(ncol(ref)), epi_idx))
det_spp1 <- det_rate(genes_chk, spp1_idx)
det_mye_other <- det_rate(genes_chk, other_mye_idx)
rm(cnt); gc(verbose = FALSE)

chk <- data.frame(
  gene = genes_chk,
  set = ifelse(genes_chk %in% ais_genes, "Epi_AIScoreH", "Macro_SPP1"),
  detection_epithelial = as.numeric(det_epi[genes_chk]),
  detection_non_epithelial = as.numeric(det_epi_other[genes_chk]),
  detection_SPP1_macrophage = as.numeric(det_spp1[genes_chk]),
  detection_other_myeloid = as.numeric(det_mye_other[genes_chk]),
  stringsAsFactors = FALSE
)

# keep AIScore genes detectable in >=10% of epithelial cells; macrophage
# markers detectable in >=10% of SPP1+ myeloid cells
keep_ais <- chk$gene[chk$set == "Epi_AIScoreH" & chk$detection_epithelial >= 0.10]
keep_macro <- chk$gene[chk$set == "Macro_SPP1" & chk$detection_SPP1_macrophage >= 0.10]
chk$kept_for_spot_scoring <- chk$gene %in% c(keep_ais, keep_macro)
message(sprintf("Kept AIScore genes: %d/%d ; macrophage markers: %d/%d",
                length(keep_ais), length(ais_genes),
                length(keep_macro), length(macro_genes)))
write.csv(chk, file.path(out_res, "signature_reference_check.csv"), row.names = FALSE)
gene_tab <- rbind(
  data.frame(set = "Epi_AIScoreH", gene = keep_ais),
  data.frame(set = "Macro_SPP1", gene = keep_macro)
)
write.csv(gene_tab, file.path(out_res, "signature_genes_used.csv"), row.names = FALSE)

# ---- spot scoring --------------------------------------------------------
objs <- qs_read(file.path(DATA, "processed", "st_objects.qs2"), nthreads = 8)
sig_list <- list(Epi_AIScoreH = keep_ais, Macro_SPP1 = keep_macro)

spot_rows <- list()
for (nm in names(objs)) {
  obj <- objs[[nm]]
  feats <- list(Epi_AIScoreH = intersect(keep_ais, rownames(obj)),
                Macro_SPP1 = intersect(keep_macro, rownames(obj)))
  if (length(feats$Epi_AIScoreH) < length(keep_ais) ||
      length(feats$Macro_SPP1) < length(keep_macro)) {
    message(sprintf("%s: genes absent from ST matrix: AIScore %d, Macrophage %d",
                    nm, length(keep_ais) - length(feats$Epi_AIScoreH),
                    length(keep_macro) - length(feats$Macro_SPP1)))
  }
  # Explicit methodology adaptation: AddModuleScore uses expression-matched
  # controls. Axis appearance alone cannot establish the original algorithm.
  obj <- NormalizeData(obj, assay = "Spatial", verbose = FALSE)
  set.seed(1)
  obj <- AddModuleScore(obj, features = feats, assay = "Spatial", name = "Sig_")
  obj$Epi_AIScoreH <- obj$Sig_1
  obj$Macro_SPP1 <- obj$Sig_2
  obj$Sig_1 <- NULL
  obj$Sig_2 <- NULL
  sc <- obj@meta.data[, c("Epi_AIScoreH", "Macro_SPP1")]
  coords <- GetTissueCoordinates(obj, scale = NULL)
  spot_rows[[nm]] <- data.frame(
    sample = nm,
    barcode = colnames(obj),
    x = coords[colnames(obj), "x"],
    y = coords[colnames(obj), "y"],
    Epi_AIScoreH = sc[colnames(obj), "Epi_AIScoreH"],
    Macro_SPP1 = sc[colnames(obj), "Macro_SPP1"],
    stringsAsFactors = FALSE
  )
  objs[[nm]] <- obj
  message(sprintf("%s: Epi mean %.4f, Macro mean %.4f", nm,
                  mean(spot_rows[[nm]]$Epi_AIScoreH),
                  mean(spot_rows[[nm]]$Macro_SPP1)))
}

spot_scores <- rbindlist(spot_rows)
setDF(spot_scores)

# attach the SpaCET class (Tumor / Stroma / Border) from step 22
spacet_csv <- file.path(out_res, "spacet_spot_proportions.csv")
stopifnot(file.exists(spacet_csv))
sp <- read.csv(spacet_csv, stringsAsFactors = FALSE)
key_s <- paste(spot_scores$sample, spot_scores$barcode, sep = "|")
key_p <- paste(sp$sample, sp$barcode, sep = "|")
spot_scores$tumor_stroma <- sp$tumor_stroma[match(key_s, key_p)]
if (anyNA(spot_scores$tumor_stroma)) stop("SpaCET class missing for some spots")
spot_scores <- spot_scores[, c("sample", "barcode", "x", "y", "tumor_stroma",
                               "Epi_AIScoreH", "Macro_SPP1")]
write.csv(spot_scores, file.path(out_res, "spot_scores.csv"), row.names = FALSE)
qs_save(objs, file.path(DATA, "processed", "st_signatures.qs2"), nthreads = 8)
cat("Saved", file.path(out_res, "spot_scores.csv"), "\n")
print(table(spot_scores$sample))
