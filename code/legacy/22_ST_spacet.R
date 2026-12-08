#!/usr/bin/env Rscript
# 22_ST_spacet.R
# SpaCET spot-level deconvolution (COAD reference) and Tumor / Stroma / Border
# classification following the paper's criteria:
#   Tumor  : SpaCET malignant fraction >= 0.5
#   Stroma : malignant fraction < 0.5 and no tumor spot among the six Visium
#            hex-lattice neighbours
#   Border : malignant fraction < 0.5 but at least one tumour spot among the
#            six neighbours (SpaCET::identify.interface, label "Interface")
# Inputs : data/processed/st_objects.qs2
# Outputs: data/processed/st_spacet.qs2
#          results/06_ST/spacet_spot_proportions.csv

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(qs2)
  library(SpaCET)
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

obj_list <- qs_read(file.path(DATA, "processed", "st_objects.qs2"),
                    nthreads = 8)

cfg <- list(
  Wang_P1 = list(
    pos = "data/spatial/coad/raw/Wang_et_al/RT_RNST2/h5_files/spatial/tissue_positions_list.csv",
    img = "data/spatial/coad/raw/Wang_et_al/RT_RNST2/h5_files/spatial/tissue_lowres_image.png"),
  Wang_P2 = list(
    pos = "data/spatial/coad/raw/Wang_et_al/RT_RST2bei/h5_files/spatial/tissue_positions_list.csv",
    img = "data/spatial/coad/raw/Wang_et_al/RT_RST2bei/h5_files/spatial/tissue_lowres_image.png"),
  GSE225857_P1 = list(
    pos = "data/spatial/coad/raw/GSE225857/C1/spatial/tissue_positions_list.csv",
    img = "data/spatial/coad/raw/GSE225857/C1/spatial/tissue_lowres_image.png"),
  GSE225857_P3 = list(
    pos = "data/spatial/coad/raw/GSE225857/C3/spatial/tissue_positions_list.csv",
    img = "data/spatial/coad/raw/GSE225857/C3/spatial/tissue_lowres_image.png")
)

read_positions <- function(path) {
  pos <- read.csv(path, header = FALSE, stringsAsFactors = FALSE)
  colnames(pos) <- c("barcode", "in_tissue", "array_row", "array_col",
                     "pxl_row", "pxl_col")
  pos
}

cache_file <- file.path(DATA, "processed", "st_spacet.qs2")
cached <- if (file.exists(cache_file)) {
  qs_read(cache_file, nthreads = 8)
} else {
  list()
}

spacet_objs <- list()
spot_rows <- list()

for (nm in names(obj_list)) {
  obj <- obj_list[[nm]]
  message("=== SpaCET: ", nm, " (", ncol(obj), " spots) ===")
  pos <- read_positions(file.path(DATA, sub("^data/", "", cfg[[nm]]$pos)))
  barcodes <- colnames(obj)
  pos <- pos[match(barcodes, pos$barcode), ]
  stopifnot(!anyNA(pos$barcode), identical(pos$barcode, barcodes))

  spot_id <- paste0(pos$array_row, "x", pos$array_col)
  stopifnot(!anyDuplicated(spot_id))

  counts <- GetAssayData(obj, assay = "Spatial", layer = "counts")
  counts <- counts[, barcodes, drop = FALSE]
  colnames(counts) <- spot_id

  coords <- data.frame(
    imagecol = pos$pxl_col,
    imagerow = pos$pxl_row,
    array_row = pos$array_row,
    array_col = pos$array_col,
    row.names = spot_id,
    stringsAsFactors = FALSE
  )

  if (!is.null(cached[[nm]]) &&
      identical(cached[[nm]]@input$counts, counts)) {
    message("  reusing cached SpaCET deconvolution (", nm, ")")
    so <- cached[[nm]]
  } else {
    set.seed(42)
    so <- create.SpaCET.object(
      counts = counts, spotCoordinates = coords,
      imagePath = file.path(DATA, sub("^data/", "", cfg[[nm]]$img)),
      platform = "Visium", organism = "human"
    )
    so <- SpaCET.quality.control(so, min.genes = 1)
    so <- SpaCET.deconvolution(so, cancerType = "COAD", coreNo = 6)
  }

  prop <- so@results$deconvolution$propMat
  message("  cell types: ", paste(rownames(prop), collapse = ", "))
  stopifnot("Malignant" %in% rownames(prop))

  so <- SpaCET.identify.interface(so, Malignant = "Malignant",
                                  MalignantCutoff = 0.5)
  iface <- so@results$CCI$interface[1, ]
  iface <- stats::setNames(as.character(iface), names(iface))
  iface[iface == "Interface"] <- "Border"

  stromal_types <- grep("CAF|fibro|endothel|pericyte|smooth muscle|stromal|mesench",
                        rownames(prop), ignore.case = TRUE, value = TRUE)
  message("  stromal cell types used: ", paste(stromal_types, collapse = ", "))
  stromal_prop <- if (length(stromal_types) > 0) {
    colSums(prop[stromal_types, , drop = FALSE])
  } else {
    rep(NA_real_, ncol(prop))
  }

  spot_rows[[nm]] <- data.frame(
    sample = nm,
    barcode = barcodes,
    spot_id = spot_id,
    x = pos$pxl_col,
    y = pos$pxl_row,
    array_row = pos$array_row,
    array_col = pos$array_col,
    malignant_prop = as.numeric(prop["Malignant", ]),
    stromal_prop = as.numeric(stromal_prop[colnames(prop)]),
    tumor_stroma = ifelse(iface[colnames(prop)] == "Tumor", "Tumor",
                          ifelse(iface[colnames(prop)] == "Border", "Border",
                                 "Stroma")),
    stringsAsFactors = FALSE
  )
  spacet_objs[[nm]] <- so
  message(sprintf("  Tumor %d / Stroma %d / Border %d",
                  sum(spot_rows[[nm]]$tumor_stroma == "Tumor"),
                  sum(spot_rows[[nm]]$tumor_stroma == "Stroma"),
                  sum(spot_rows[[nm]]$tumor_stroma == "Border")))
  rm(so); gc(verbose = FALSE)
}

spot_df <- do.call(rbind, spot_rows)
rownames(spot_df) <- NULL
write.csv(spot_df, file.path(out_res, "spacet_spot_proportions.csv"),
          row.names = FALSE)
qs_save(spacet_objs, file.path(DATA, "processed", "st_spacet.qs2"),
        nthreads = 8)
cat("Saved", file.path(DATA, "processed", "st_spacet.qs2"), "\n")
print(table(spot_df$sample, spot_df$tumor_stroma))
