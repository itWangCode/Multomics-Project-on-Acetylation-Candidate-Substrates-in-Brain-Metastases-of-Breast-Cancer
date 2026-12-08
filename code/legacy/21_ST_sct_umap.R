#!/usr/bin/env Rscript
# 21_ST_sct_umap.R
# SCTransform (v2) normalisation, 30-PC PCA and UMAP for each Visium section.
# Input : data/processed/st_qc_list.qs2
# Output: data/processed/st_objects.qs2  (named list of Seurat objects with
#         Spatial + SCT assays, pca/umap reductions, coordinates and H&E image)

suppressPackageStartupMessages({
  library(Seurat)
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
in_qs2 <- file.path(DATA, "processed", "st_qc_list.qs2")
stopifnot(file.exists(in_qs2))

objs <- qs_read(in_qs2, nthreads = 8)
message("Loaded ", length(objs), " sections: ", paste(names(objs), collapse = ", "))

for (nm in names(objs)) {
  obj <- objs[[nm]]
  t0 <- Sys.time()
  DefaultAssay(obj) <- "Spatial"
  obj <- SCTransform(obj, assay = "Spatial", new.assay.name = "SCT",
                     vst.flavor = "v2", verbose = FALSE)
  obj <- RunPCA(obj, assay = "SCT", npcs = 30, verbose = FALSE)
  obj <- RunUMAP(obj, reduction = "pca", dims = 1:30,
                 seed.use = 42, verbose = FALSE)
  objs[[nm]] <- obj
  message(sprintf("%s: %d spots, %d variable genes, SCT+PCA30+UMAP done in %.1f s",
                  nm, ncol(obj), length(VariableFeatures(obj)),
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

out_qs2 <- file.path(DATA, "processed", "st_objects.qs2")
qs_save(objs, out_qs2, nthreads = 8)
cat("Saved", out_qs2, "\n")
