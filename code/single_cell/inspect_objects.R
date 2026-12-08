args <- commandArgs(trailingOnly=FALSE)
script <- sub('^--file=', '', args[grepl('^--file=', args)])
root <- normalizePath(file.path(dirname(script),'..','..'),winslash='/',mustWork=TRUE)
.libPaths(c(file.path(root,'environment/R-library'), .libPaths()))
library(qs2)
out <- file.path(root,'results/audit_single_spatial/object_checks')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
for (f in c('st_qc_list','st_objects','st_signatures','scrna_malignant','scrna_atlas')) {
  cat('Inspecting', f, '\n')
  family <- if(startsWith(f,'st_'))'spatial' else 'single_cell'
  x <- qs_read(file.path(root,'data',family,'coad','processed',paste0(f,'.qs2')))
  if (startsWith(f,'st_')) {
    rows <- lapply(names(x), function(nm) {
      m <- attr(x[[nm]], 'meta.data')
      write.csv(m, file.path(out,paste0(f,'_',nm,'_metadata.csv')))
      data.frame(object=f,sample=nm,n_observations=nrow(m),n_metadata_columns=ncol(m))
    })
    write.csv(do.call(rbind,rows),file.path(out,paste0(f,'_summary.csv')),row.names=FALSE)
  } else {
    cat('List keys:',names(x),'\n')
    o <- if (is.list(x)) x$seurat else x
    m <- attr(o,'meta.data')
    write.csv(m,file.path(out,paste0(f,'_metadata.csv')))
    if (is.list(x)) {
      text_keys <- setdiff(names(x),c('seurat','meta'))
      capture.output(str(x[text_keys],max.level=3),file=file.path(out,paste0(f,'_parameters.txt')))
    }
    cat('cells:',nrow(m),'samples:',length(unique(m$sample)),'patients:',length(unique(m$patient)),'\n')
    if ('celltype'%in%names(m)) print(table(m$celltype))
    if ('cellstate'%in%names(m)) print(table(m$cellstate))
  }
  rm(x);gc()
}
writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
