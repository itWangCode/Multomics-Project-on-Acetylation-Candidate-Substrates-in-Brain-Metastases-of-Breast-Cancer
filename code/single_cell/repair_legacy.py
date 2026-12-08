"""One-time, documented repairs of legacy scRNA/ST/pathomics scripts."""
from pathlib import Path
import re
import shutil

raise SystemExit("Historical patch generator already applied. Use code/legacy for reviewed scripts; do not reapply patches to final code.")
ROOT = Path(__file__).resolve().parents[2]
S = ROOT / "scripts"
BACK = ROOT / "audit_single_spatial/original_scripts"
BACK.mkdir(exist_ok=True)


def edit(name, function):
    p = S / name
    before = p.read_text(encoding="utf-8-sig")
    after = function(before)
    if after != before:
        if not (BACK / name).exists():
            shutil.copy2(p, BACK / name)
        p.write_text(after, encoding="utf-8")
        print("REPAIRED", name)


BOOTSTRAP = '''# Resolve the shared configuration after relocation; no author-machine paths.
.root <- Sys.getenv("BCMC_PROJECT_ROOT", unset = getwd())
.sources <- c(file.path(.root, "scripts", "00_common.R"),
              file.path(.root, "code", "legacy", "00_common.R"),
              file.path(.root, "code", "legacy", "scripts", "00_common.R"))
.args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(.args)) .sources <- c(file.path(dirname(normalizePath(sub("^--file=", "", .args[1]))), "00_common.R"), .sources)
.sources <- .sources[file.exists(.sources)]
if (!length(.sources)) stop("Cannot find 00_common.R; set BCMC_PROJECT_ROOT or run from project root")
source(.sources[1], encoding = "UTF-8")
'''

names = [p.name for p in S.glob("10_scRNA*.R")] + [p.name for p in S.glob("11_scRNA*.R")]
names += [p.name for p in S.glob("2*.R")]
for name in names:
    def paths(x):
        x = re.sub(r'PROJ <- "d:/AAA[^\n]+"\nsetwd\(PROJ\)\nsource\("scripts/00_common.R"\)\n', BOOTSTRAP, x)
        x = re.sub(r'PROJ <- "d:/AAA[^\n]+"\n', BOOTSTRAP, x)
        x = re.sub(r'source\("d:/AAA[^\n]+00_common.R"\)\n', BOOTSTRAP, x)
        x = x.replace('root <- normalizePath(".")', BOOTSTRAP + 'root <- PROJ')
        # Spatial original data remain in the legacy data directory after relocation.
        x = x.replace('file.path(root, "data", "processed"', 'file.path(DATA, "processed"')
        x = x.replace('file.path(root, "inputs", "derived"', 'file.path(INPUT, "derived"')
        x = x.replace('file.path(root, "results", "06_ST")', 'file.path(RES, "06_ST")')
        x = x.replace('file.path(root, "data", "ST")', 'file.path(DATA, "ST")')
        return x
    edit(name, paths)

# CNV thresholds must be based on non-malignant reference scores, never on an
# epithelial median that mechanically calls half of all epithelium malignant.
for name, source, neutral in [('10_scRNA_02a_infercnv_run.R','ed',1), ('10_scRNA_02b_fastcnv.R','gs',0)]:
    def cnv(x, source=source, neutral=neutral):
        x = x.replace('sample(b_cells, 250), sample(t_cells, 250)',
                      'sample(b_cells, min(250L, length(b_cells))), sample(t_cells, min(250L, length(t_cells)))')
        marker = 'epi_in <- intersect(epi_cells, colnames(' + source + '))'
        addition = f'''ref_in <- intersect(ref_cells, colnames({source}))
if (length(ref_in) < 50) stop("At least 50 non-malignant CNV reference cells are required")
reference_scores <- Matrix::colMeans(abs({source}[, ref_in, drop = FALSE] - {neutral}))
reference_threshold <- unname(quantile(reference_scores, 0.99, na.rm = TRUE))
fwrite(data.frame(cell = ref_in, cnv_score = as.numeric(reference_scores)),
       file.path(SC_RES, "cnv_reference_scores.csv"))
'''
        x = x.replace(marker, addition + marker)
        x = x.replace('method = "infercnv",', 'method = "infercnv",\n  reference_scores = reference_scores,')
        x = x.replace('method = "fastCNV",', 'method = "fastCNV",\n  reference_scores = reference_scores,')
        x = x.replace('params = list(', 'params = list(reference_threshold = reference_threshold,\n                threshold_rule = "99th percentile of non-malignant reference CNV scores; exploratory", ', 1)
        x = x.replace('cut(seq_along(g), breaks = nb, labels = FALSE)', 'if (nb == 1L) rep(1L, length(g)) else cut(seq_along(g), breaks = nb, labels = FALSE)')
        x = x.replace('cut(seq_along(idx), breaks = nb, labels = FALSE)', 'if (nb == 1L) rep(1L, length(idx)) else cut(seq_along(idx), breaks = nb, labels = FALSE)')
        x = x.replace('GO_FILE <- "D:/AAA生信课程/论文复现/011/inputs/gene_order_hg38.txt"',
                      'GO_FILE <- Sys.getenv("GENE_ORDER_HG38", file.path(INPUT, "resources", "gene_order_hg38.txt"))')
        return x
    edit(name, cnv)

def malignant(x):
    a = x.index('cnv_med <- median(epi$cnv_score)')
    b = x.index('\ncrit <- data.frame(', a)
    x = x[:a] + '''cnv_med <- median(epi$cnv_score)
cnv_thr <- atlas$cnv_params$reference_threshold
if (is.null(cnv_thr) || !is.finite(cnv_thr)) {
  stop("Legacy atlas lacks a reference-derived CNV threshold. Rerun 02a/02b and 02c; epithelial median is not a valid malignancy threshold.")
}
malig_flag <- is.finite(epi$cnv_score) & epi$cnv_score > cnv_thr
annotated_malignant <- rep(FALSE, ncol(epi))
malig <- malig_flag | annotated_malignant
if (sum(malig) < 100) stop("Too few reference-threshold CNV-high epithelial cells for robust reclustering")
''' + x[b:]
    x = x.replace('epithelial_cnv_gt_median', 'epithelial_cnv_gt_reference_threshold')
    x = x.replace('epithelial_cnv_le_median', 'epithelial_cnv_le_reference_threshold')
    x = x.replace('CNV score > median of epithelial cells OR original malignant annotation (none present)',
                  'CNV score > 99th percentile of non-malignant reference scores; putative malignant, not histological proof')
    x = x.replace('stopifnot(length(ai_genes) >= 100)', '''if (length(ai_genes) / length(ai_genes_all) < 0.8) stop("<80% substrate gene coverage")
warning("Legacy keys named AIScore refer to an UNWEIGHTED 110-substrate module; they are not the 15-gene Cox AIScore or measured acetylation")''')
    x = x.replace('params = list(pca_dims', 'params = list(signature_definition = "110-substrate unweighted expression module, NOT 15-gene AIScore",\n                cnv_threshold = cnv_thr, pca_dims')
    x = x.replace('mat_log <- as.matrix(expr_log)', '''dense_gb <- 8 * prod(dim(expr_log)) / 1024^3
if (dense_gb > as.numeric(Sys.getenv("SC_MAX_DENSE_GB", "4"))) stop("ssGSEA dense matrix exceeds SC_MAX_DENSE_GB; use rank-based sparse scoring or a larger memory budget")
mat_log <- as.matrix(expr_log)''')
    return x
edit('11_scRNA_01_malignant_aiscore.R', malignant)

# Use official CellChat by default; retain custom accelerator only as an explicit
# opt-in. Merged-cell permutations do not test patient-level H-v-L differences.
def cellchat(x):
    a = x.index('Rcpp::sourceCpp(')
    b = x.index('\nset_status("computeCommunProb"', a)
    x = x[:a] + '''nboot <- as.integer(Sys.getenv("CELLCHAT_NBOOT", "1000"))
if (nboot < 100) stop("CELLCHAT_NBOOT must be >=100 (1000 recommended)")
if (Sys.getenv("CELLCHAT_ENGINE", "official") == "fast") {
  warning("Custom CellChat accelerator: audit dependency version; truncatedMean differs from official triMean default")
  Rcpp::sourceCpp(file.path(dirname(.sources[1]), "cellchat_trimmean.cpp"))
  source(file.path(dirname(.sources[1]), "cellchat_fast_prob.R"))
  cellchat <- computeCommunProb_fast(cellchat, type = "truncatedMean", trim = 0.1,
                                   nboot = nboot, seed.use = 1, nthreads = 8)
} else {
  cellchat <- computeCommunProb(cellchat, type = "triMean", nboot = nboot, seed.use = 1)
}
warning("Pooled CellChat is descriptive. Its connection permutation P values do not test between-patient differential communication.")
''' + x[b:]
    x = x.replace('paste0("nboot=20; ",', 'paste0("nboot=", nboot, "; ",')
    x = x.replace('Differential L-R: Epi_AIScoreH vs Epi_AIScoreL to Myeloid', 'Descriptive L-R probability ratios: substrate-module H/L to Myeloid')
    x = x.replace('name = "-log10 p"', 'name = "-log10 connection P"')
    return x
edit('11_scRNA_03_cellchat.R', cellchat)
for f in ['11_scRNA_05_fig5H_fix.R','11_scRNA_05_panels.R']:
    edit(f, lambda x: x.replace('Differential L-R: Epi_AIScoreH vs Epi_AIScoreL to Myeloid', 'Descriptive L-R probability ratios: substrate-module H/L to Myeloid').replace('nboot = 20)', 'pooled connection permutation)'))
edit('11_scRNA_04_summary.R', lambda x: x.replace('cc_cells, cc_cells, 7329, 7329,', 'cc_cells, cc_cells, if (is.null(mye_ann)) NA else sum(mye_ann$n_cells), if (is.null(mye_ann)) NA else sum(mye_ann$n_cells),'))
edit('11_scRNA_02_myeloid.R', lambda x: x.replace('RColorBrewer::brewer.pal(12, "Paired")[seq_along(sub_levels)]', 'grDevices::colorRampPalette(RColorBrewer::brewer.pal(12, "Paired"))(length(sub_levels))'))

# Explicit full-resolution coordinates avoid applying the lowres scale twice.
for f in ['23_ST_signatures.R','24_ST_figures.R','26_ST_export_commot.R']:
    edit(f, lambda x: x.replace('GetTissueCoordinates(obj)', 'GetTissueCoordinates(obj, scale = NULL)'))

def enrich(x):
    x = x.replace('de <- tryCatch(FindMarkers(o,', '''DefaultAssay(o) <- "Spatial"
  o <- NormalizeData(o, assay = "Spatial", verbose = FALSE)
  de <- tryCatch(FindMarkers(o, assay = "Spatial",''')
    x = x.replace('if (length(up) < 5) up <- head(de$gene[order(-de$avg_log2FC)], 100)',
                  'if (length(up) < 5) { message("Insufficient FDR-significant upregulated genes: ", nm); next }')
    x = x.replace('rp <- tryCatch(enrichPathway(eg$ENTREZID, organism = "human", pvalueCutoff = 1,',
                  '''bg <- bitr(rownames(o)[Matrix::rowSums(GetAssayData(o, assay = "Spatial", layer = "counts") > 0) >= 0.1 * ncol(o)],
             fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  rp <- tryCatch(enrichPathway(eg$ENTREZID, universe = unique(bg$ENTREZID), organism = "human", pvalueCutoff = 1,''')
    x = x.replace('df <- df[order(df$p.adjust), ][1:min(10, nrow(df)), ]',
                  'df <- df[is.finite(df$p.adjust) & df$p.adjust < 0.05, , drop = FALSE]\n  if (!nrow(df)) next\n  df <- head(df[order(df$p.adjust), , drop = FALSE], 10)')
    x = x.replace('library(qs2); library(Seurat);', 'library(qs2); library(Seurat); library(Matrix);')
    return x
edit('25_ST_enrichment.R', enrich)

# COMMOT operates on whole pathways here; no claim that the sum is a single LR.
def commot(x):
    x = x.replace('PROJ = Path(r"d:/AAA生信课程/论文复现/016")',
                  'PROJ = Path(os.environ.get("BCMC_PROJECT_ROOT", Path(__file__).resolve().parents[1]))')
    x = x.replace('pathway=pw, lr=PATHWAYS[pw],', 'pathway=pw, lr="PATHWAY_SUM",')
    x = x.replace('"MDK-NCL spatial signaling"', '"MK pathway spatial signaling (all inferred LR pairs)"')
    x = x.replace('"SPP1-CD44 spatial signaling"', '"SPP1 pathway spatial signaling (all inferred LR pairs)"')
    x = x.replace('a.obsm["spatial"] = coords[["x", "y"]].to_numpy()', '''a.obsm["spatial"] = coords[["x", "y"]].to_numpy()
    if not np.isfinite(a.obsm["spatial"]).all() or pd.DataFrame(a.obsm["spatial"]).duplicated().any():
        raise ValueError("Spatial coordinates must be finite, unique tissue coordinates")''')
    return x
edit('27_ST_commot.py', commot)

# A 50-gene panel is not a whole-cell library. Require full-library totals;
# longitudinal comparisons use paired patients and BH adjustment.
def treatment(x):
    x = x.replace('from pathlib import Path', 'from pathlib import Path\nimport os')
    x = x.replace('from scipy.stats import mannwhitneyu', 'from scipy.stats import wilcoxon\nfrom scipy.stats import false_discovery_control')
    x = x.replace('PROJ = Path(r"d:/AAA生信课程/论文复现/016")',
                  'PROJ = Path(os.environ.get("BCMC_PROJECT_ROOT", Path(__file__).resolve().parents[1]))')
    x = x.replace('lib = np.asarray(M.sum(axis=0)).ravel()\n    lib[lib == 0] = 1', '''if "total_counts_full_matrix" not in cells:
        raise ValueError("Need total_counts_full_matrix computed from ALL genes; the 50-gene panel sum is not a valid library size")
    lib = cells["total_counts_full_matrix"].to_numpy(dtype=float)
    if not np.isfinite(lib).all() or (lib <= 0).any():
        raise ValueError("Invalid full-library totals")''')
    a = x.index('                u = mannwhitneyu(')
    b = x.index('    pd.DataFrame(tests).to_csv(', a)
    x = x[:a] + '''                paired = g[g.stage.isin([order[i], order[j]])].pivot(index="Patient", columns="stage", values="pct_high").dropna()
                if len(paired) >= 3:
                    diff = paired[order[i]] - paired[order[j]]
                    p = 1.0 if np.allclose(diff, 0) else wilcoxon(diff).pvalue
                    tests.append(dict(panel="5Q", group1=order[i], group2=order[j],
                                      n_pairs=len(paired), P=float(p), method="paired patient Wilcoxon"))
    if tests:
        adj = false_discovery_control([t["P"] for t in tests], method="bh")
        for t, q in zip(tests, adj):
            t["FDR"] = float(q)
''' + x[b:]
    x = x.replace('score = (score - score.mean()) / score.std()',
                  'if not idx or np.std(score) == 0:\n        raise ValueError("No informative signature genes in panel")\n    score = (score - score.mean()) / score.std()')
    return x
edit('28_GSE236581_5QR.py', treatment)
