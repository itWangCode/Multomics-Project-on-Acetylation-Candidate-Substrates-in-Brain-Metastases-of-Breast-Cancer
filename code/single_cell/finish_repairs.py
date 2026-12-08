from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=root/'scripts'
for name in ['20_ST_load_qc.R','22_ST_spacet.R']:
    p=s/name;x=p.read_text(encoding='utf-8')
    x=x.replace('file.path("data", "ST",','file.path(DATA, "ST",')
    x=x.replace('file.path(root, cfg[[nm]]$pos)','file.path(DATA, sub("^data/", "", cfg[[nm]]$pos))')
    x=x.replace('file.path(root, cfg[[nm]]$img)','file.path(DATA, sub("^data/", "", cfg[[nm]]$img))')
    x=x.replace('ncol(cached[[nm]]@input$counts) == ncol(counts)',
                'identical(cached[[nm]]@input$counts, counts)')
    p.write_text(x,encoding='utf-8')
p=s/'24_ST_figures.R';x=p.read_text(encoding='utf-8')
x=x.replace('sprintf("R = %.2f, p %s"','sprintf("R = %.2f, naive P %s"')
x=x.replace('method = "Spearman rank correlation, spot level (exact = FALSE)"',
            'method = "Descriptive Spearman at spot level; naive P ignores spatial dependence; not patient-level evidence"')
x=x.replace('write.csv(spacor, file.path(out_res, "spacor_results.csv"), row.names = FALSE)',
'''spacor$naive_FDR_across_sections <- p.adjust(spacor$p_value, method = "BH")
spacor$spatial_dependence_adjusted <- FALSE
write.csv(spacor, file.path(out_res, "spacor_results.csv"), row.names = FALSE)''')
p.write_text(x,encoding='utf-8')
p=s/'23_ST_signatures.R';x=p.read_text(encoding='utf-8')
x=x.replace('ais_genes <- unique(s8$Substrate)',
'''ais_genes <- unique(s8$Substrate)
warning("Legacy Epi_AIScoreH keys denote a 110-substrate expression MODULE, not the 15-gene Cox AIScore. Seven macrophage genes are not specific proof of SPP1+ macrophage abundance.")''')
x=x.replace('stopifnot(length(ais_genes) == 110)',
            'stopifnot(length(ais_genes) == 110)')
x=x.replace('ref_file <- file.path(root, "data", "processed",', 'ref_file <- file.path(DATA, "processed",')
x=x.replace('  # Seurat AddModuleScore on log-normalised Spatial data (the published\n  # Fig. 6E-H axes are centred at zero with negative values, which is the\n  # AddModuleScore scale rather than the UCell 0-1 scale)',
'''  # Explicit methodology adaptation: AddModuleScore uses expression-matched
  # controls. Axis appearance alone cannot establish the original algorithm.''')
p.write_text(x,encoding='utf-8')
p=s/'25_ST_enrichment.R';x=p.read_text(encoding='utf-8')
x=x.replace('  up <- de$gene[de$p_val_adj < 0.05 & de$avg_log2FC > 0]',
'''  # Remove the genes defining the high/high spots to reduce tautological enrichment.
  defining <- unique(c(fread(file.path(INPUT,"derived","DataS8.csv"))$Substrate,
                       "SPP1","CD68","CD14","APOE","C1QA","C1QB","C1QC"))
  up <- setdiff(de$gene[de$p_val_adj < 0.05 & de$avg_log2FC > 0], defining)''')
x=x.replace('universe = unique(bg$ENTREZID)', 'universe = unique(bg$ENTREZID[!bg$SYMBOL %in% defining])')
p.write_text(x,encoding='utf-8')
p=s/'cellchat_trimmean.cpp';x=p.read_text(encoding='utf-8')
x=x.replace('  if (group.size() != nC)',
'''  if (K < 1) Rcpp::stop("K must be positive");
  if (nthreads < 1) Rcpp::stop("nthreads must be positive");
  for (int c = 0; c < group.size(); ++c)
    if (group[c] == NA_INTEGER || group[c] < 0 || group[c] >= K)
      Rcpp::stop("group values must be integers in 0..K-1 without NA");
  if (group.size() != nC)''')
p.write_text(x,encoding='utf-8')
p=s/'cellchat_fast_prob.R';x=p.read_text(encoding='utf-8')
x=x.replace('  stopifnot(type == "truncatedMean")',
'''  stopifnot(type == "truncatedMean", nboot >= 100, nthreads >= 1,
            is.finite(trim), trim >= 0, trim < 0.5)
  warning("Custom accelerator has not been version-matched against the current official CellChat; use official engine for primary analyses")''')
x=x.replace('  data.use <- data / max(data)',
'''  if (any(!is.finite(data)) || any(data < 0) || max(data) <= 0)
    stop("CellChat expression matrix must be finite, nonnegative and nonzero")
  data.use <- data / max(data)''')
p.write_text(x,encoding='utf-8')
print('Final logic/path repairs complete')
