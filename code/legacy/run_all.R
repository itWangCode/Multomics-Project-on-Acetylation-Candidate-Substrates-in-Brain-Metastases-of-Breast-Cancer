# Compatibility entrypoint: audited COAD only. Full supported modalities: code/run_pipeline.py
argv <- commandArgs(FALSE)
script <- sub("^--file=", "", argv[grepl("^--file=", argv)])
root <- normalizePath(file.path(dirname(script), "..", ".."), winslash="/")
Sys.setenv(BCMC_PROJECT_ROOT=root, BCMC_COMMON_R=file.path(root,"code","legacy","00_common.R"))
.libPaths(c(file.path(root,"environment","R-library"),.libPaths()))
message("Running audited COAD; all supported modalities use python code/run_pipeline.py")
source(file.path(root,"code","audit_bulk","audit_cohort_integrity.R"),encoding="UTF-8")
source(file.path(root,"code","audit_bulk","run_coad_validation.R"),encoding="UTF-8")
