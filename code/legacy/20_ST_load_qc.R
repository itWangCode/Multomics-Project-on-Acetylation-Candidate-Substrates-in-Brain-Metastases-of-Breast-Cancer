#!/usr/bin/env Rscript
# 20_ST_load_qc.R
# Figure 6A-D input step 1: load four Visium sections (Wang et al. 2 cases,
# GSE225857 sample 1 and sample 3), attach spatial coordinates + H&E image,
# apply the paper's spot QC (nFeature >= 200 & nCount >= 500).
# Outputs:
#   data/processed/st_qc_list.qs2   list of Seurat objects (one per section)
#   results/06_ST/qc_spots.csv      QC counts before/after

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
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
root <- PROJ
stopifnot(dir.exists(file.path(DATA, "raw")))
out_res <- file.path(RES, "06_ST")
dir.create(out_res, recursive = TRUE, showWarnings = FALSE)

samples <- list(
  list(id = "Wang_P1", cohort = "Wang_et_al", type = "h5",
       dir = file.path(DATA, "raw", "Wang_et_al", "RT_RNST2", "h5_files")),
  list(id = "Wang_P2", cohort = "Wang_et_al", type = "h5",
       dir = file.path(DATA, "raw", "Wang_et_al", "RT_RST2bei", "h5_files")),
  list(id = "GSE225857_P1", cohort = "GSE225857", type = "mtx",
       dir = file.path(DATA, "raw", "GSE225857", "C1")),
  list(id = "GSE225857_P3", cohort = "GSE225857", type = "mtx",
       dir = file.path(DATA, "raw", "GSE225857", "C3"))
)

load_slice <- function(s) {
  if (s$type == "h5") {
    obj <- Load10X_Spatial(
      data.dir = s$dir,
      filename = "filtered_feature_bc_matrix.h5",
      assay = "Spatial",
      slice = s$id,
      filter.matrix = TRUE,
      image.name = "tissue_lowres_image.png"
    )
  } else {
    counts <- Read10X(data.dir = s$dir, gene.column = 2)
    obj <- CreateSeuratObject(counts = counts, project = s$id,
                              assay = "Spatial", min.cells = 0, min.features = 0)
    img <- Read10X_Image(
      image.dir = file.path(s$dir, "spatial"),
      image.name = "tissue_lowres_image.png",
      assay = "Spatial", slice = s$id,
      filter.matrix = TRUE, cells = colnames(obj)
    )
    obj[[s$id]] <- img
  }
  obj$sample <- s$id
  obj$cohort <- s$cohort
  obj
}

qc_rows <- list()
objs <- list()

for (s in samples) {
  message("Loading ", s$id, " ...")
  obj <- load_slice(s)
  n_raw <- ncol(obj)
  nf_raw <- obj$nFeature_Spatial
  nc_raw <- obj$nCount_Spatial
  message(sprintf("  raw spots: %d ; median genes %.1f ; median counts %.0f",
                  n_raw, median(nf_raw), median(nc_raw)))

  keep <- nf_raw >= 200 & nc_raw >= 500
  obj <- obj[, keep]
  n_qc <- ncol(obj)

  qc_rows[[s$id]] <- data.frame(
    sample = s$id,
    cohort = s$cohort,
    spots_raw = n_raw,
    spots_qc = n_qc,
    pct_retained = round(100 * n_qc / n_raw, 2),
    median_genes_raw = median(nf_raw),
    median_counts_raw = median(nc_raw),
    median_genes_qc = median(obj$nFeature_Spatial),
    median_counts_qc = median(obj$nCount_Spatial),
    stringsAsFactors = FALSE
  )
  message(sprintf("  QC kept: %d spots", n_qc))
  objs[[s$id]] <- obj
}

qc_df <- do.call(rbind, qc_rows)
rownames(qc_df) <- NULL
write.csv(qc_df, file.path(out_res, "qc_spots.csv"), row.names = FALSE)
print(qc_df)

attr(objs, "samples") <- do.call(rbind, lapply(samples, as.data.frame,
                                               stringsAsFactors = FALSE))
qs_save(objs, file.path(DATA, "processed", "st_qc_list.qs2"), nthreads = 8)
cat("Saved", file.path(DATA, "processed", "st_qc_list.qs2"), "\n")
cat("Total QC spots:", sum(qc_df$spots_qc), "\n")
