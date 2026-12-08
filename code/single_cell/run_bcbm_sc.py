"""Auditable sparse analysis of 3 independent human BCBM cases, GSE186344.

This validates the substrate-transcription methodology; it does not equate a
110-substrate expression module with the paper's trained 15-gene Cox AIScore.
Original author MTC/MTCs labels are retained, never inferred from a median CNV.
No UMAP coordinates are used as spatial coordinates. No cell-level clinical tests.
"""
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import re
import sys
from datetime import datetime, timezone
import importlib.metadata as md

import numpy as np
import pandas as pd
import scipy.io
from scipy import sparse
from scipy.stats import rankdata, false_discovery_control
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def find_root(explicit=None):
    if explicit:
        return Path(explicit).resolve()
    for d in [Path.cwd(), *Path(__file__).resolve().parents]:
        if (d / "data/single_cell/bcbm/GSE186344").exists():
            return d
        if (d / "datasets/bcbm/sc_spatial/GSE186344").exists():
            return d
    raise FileNotFoundError("Set --root to BCMC project directory")


def barcode_key(s):
    match = re.search(r"[ACGT]{16}", str(s))
    if not match:
        raise ValueError(f"Cannot resolve a 16nt barcode: {s}")
    return match.group(0)


def gene_set_score(logx, genes, signature, seed=42):
    """Mean logCP10K minus 50 expression-matched controls per signature gene.

    Controls are fixed within each patient; no case/control outcome is consulted.
    Duplicate selected controls are used once. Not named Seurat AddModuleScore.
    """
    idx = np.flatnonzero(np.isin(genes, signature))
    if not len(idx):
        raise ValueError("No signature genes found")
    means = np.asarray(logx.mean(axis=1)).ravel()
    detected = np.flatnonzero(means > 0)
    bins = np.full(len(genes), -1)
    order = detected[np.argsort(means[detected], kind="stable")]
    bins[order] = np.minimum(23, np.arange(len(order)) * 24 // max(1, len(order)))
    rng = np.random.default_rng(seed)
    controls = []
    for i in idx:
        pool = np.setdiff1d(np.flatnonzero(bins == bins[i]), idx)
        if not len(pool):
            continue
        controls.extend(rng.choice(pool, size=min(50, len(pool)), replace=False))
    controls = np.unique(controls)
    if not len(controls):
        raise ValueError("No suitable expression-matched control genes")
    raw = np.asarray(logx[idx].mean(axis=0)).ravel()
    background = np.asarray(logx[controls].mean(axis=0)).ravel()
    return raw - background, raw, controls


def rank_scores(counts, genes, signature, maxrank=1500):
    """Whole-transcriptome average-rank scores, including zero ties.

    'rank_recovery_1500' = mean(max(0,1-rank/1500)) over all available signature
    genes. 'mean_rank_percentile' = mean((G-rank)/(G-1)). These simple transparent
    scores are not claimed to be UCell, AUCell, singscore or independent methods.
    """
    x = counts.tocsc()
    idx = np.flatnonzero(np.isin(genes, signature))
    top, pct = np.zeros(x.shape[1]), np.zeros(x.shape[1])
    dense = np.zeros(x.shape[0], dtype=float)
    for c in range(x.shape[1]):
        a, b = x.indptr[c:c + 2]
        dense.fill(0)
        dense[x.indices[a:b]] = x.data[a:b]
        ranks = rankdata(-dense, method="average")[idx]
        top[c] = np.maximum(0, 1 - ranks / maxrank).mean()
        pct[c] = ((len(genes) - ranks) / max(1, len(genes) - 1)).mean()
    return top, pct


def broad_label(s):
    if s in ["MTC", "MTCs"]:
        return "Tumor_author_MTC"
    if s.startswith("MAMs"):
        return "Macrophage_author_MAM"
    if s.startswith("T:") or s == "Treg":
        return "T_cell"
    if s.startswith("B-"):
        return "B_cell"
    if s.startswith("EC-"):
        return "Endothelial"
    if s.startswith("PC-"):
        return "Pericyte"
    if s.startswith("MSC-like"):
        return "MSC_like"
    return s


def analyse(args):
    root = find_root(args.root)
    newdata = root / "data/single_cell/bcbm/GSE186344"
    data = Path(args.data) if args.data else newdata if newdata.exists() else root / "datasets/bcbm/sc_spatial/GSE186344"
    out = Path(args.out) if args.out else root / "results/bcbm/single_cell"
    out.mkdir(parents=True, exist_ok=True)
    inputfile = Path(args.substrates) if args.substrates else next(p for p in [
        root / "data/references/derived/DataS8.csv",root / "data/references/derived/substrates_110.csv",
        root / "data/legacy/inputs/derived/DataS8.csv", root / "inputs/derived/DataS8.csv",
        root / "BCMC/data/references/derived/DataS8.csv"] if p.exists())
    sigtable = pd.read_csv(inputfile)
    sigcol = next(c for c in ["Substrate","substrate","gene","symbol"] if c in sigtable)
    original_signature = sigtable[sigcol].dropna().drop_duplicates().tolist()
    sys.path.insert(0,str(root/'code/methodology/src'))
    from acetylomics.identifiers import active_prior, PRIOR_EXCLUSIONS
    from acetylomics.plotting import apply_style,save_figure,SOFT_PALETTE
    apply_style()
    signature = active_prior(original_signature)
    macro = ["SPP1", "CD68", "CD14", "APOE", "C1QA", "C1QB", "C1QC"]
    qc, coverage, allcells, pseudobulk, geneprofiles, manifests, lr_rows = [], [], [], [], [], [], []
    reference_frames, reference_counts = [], []
    for patient_i in [1, 2, 3]:
        patient = f"Breast_{patient_i}"
        gsm = f"GSM564589{patient_i}"
        d = data / patient
        prefix = f"{gsm}_{patient}_"
        files = {s: d / f"{prefix}{s}" for s in ["matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz", "Cell_Types_Annotations.csv.gz"]}
        for suffix, path in files.items():
            if not path.exists() or path.stat().st_size < 100:
                raise FileNotFoundError(path)
            sha = hashlib.sha256()
            with path.open("rb") as f:
                while block := f.read(4 * 1024 * 1024):
                    sha.update(block)
            with gzip.open(path, "rb") as f:
                while f.read(4 * 1024 * 1024):
                    pass  # Checks gzip CRC/trailing uncompressed size.
            manifests.append(dict(patient=patient, gsm=gsm, filename=path.name, bytes=path.stat().st_size,
                                  sha256=sha.hexdigest(), gzip_crc="PASS",
                                  source_url=f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5645nnn/{gsm}/suppl/{path.name}"))
        with gzip.open(files["matrix.mtx.gz"], "rb") as f:
            counts = scipy.io.mmread(f).tocsr()
        features = pd.read_csv(files["features.tsv.gz"], sep="\t", header=None)
        barcodes = pd.read_csv(files["barcodes.tsv.gz"], header=None)[0].astype(str)
        ann = pd.read_csv(files["Cell_Types_Annotations.csv.gz"])
        ann["key"] = ann.iloc[:, 0].map(barcode_key)
        author_annotation_rows = len(ann)
        # Breast_1 annotations contain a documented conflicting 16nt barcode
        # (T-cell vs MTCs with different author prefixes). The raw matrix has one
        # column. Exclude this ambiguous barcode, never choose a preferred label.
        duplicated_keys = ann.loc[ann.key.duplicated(keep=False), "key"].unique()
        conflicts = ann[ann.key.isin(duplicated_keys)].copy()
        conflicts.to_csv(out/f"{patient}_ambiguous_annotation_barcodes_excluded.csv",index=False)
        ann = ann[~ann.key.isin(duplicated_keys)].copy()
        keys = barcodes.map(barcode_key)
        if keys.duplicated().any():
            raise ValueError("Barcode collision after normalization")
        assert counts.shape == (len(features), len(barcodes)), "Matrix/feature/barcode dimensions disagree"
        if (counts.data < 0).any() or not np.allclose(counts.data, np.round(counts.data)):
            raise ValueError("Expected nonnegative integer UMI counts")
        counts.eliminate_zeros()
        counts.sum_duplicates()
        library = np.asarray(counts.sum(axis=0)).ravel()
        detected = np.asarray((counts > 0).sum(axis=0)).ravel()
        symbols = features.iloc[:, 1].astype(str).to_numpy()
        mt = np.char.startswith(symbols.astype(str), "MT-")
        mtpct = np.divide(100 * np.asarray(counts[mt].sum(axis=0)).ravel(), library,
                          out=np.full(len(library), np.nan), where=library > 0)
        labels = ann.set_index("key")["Cell_Type"].reindex(keys).to_numpy()
        meta = pd.DataFrame(dict(patient=patient, gsm=gsm, barcode=barcodes,
                                 author_celltype=labels, total_counts=library, n_genes=detected, percent_mt=mtpct))
        meta["qc_pass"] = (detected >= args.min_genes) & (library >= args.min_counts) & (mtpct <= args.max_mt)
        meta["author_annotated"] = meta.author_celltype.notna()
        meta["analysis_included"] = meta.qc_pass & meta.author_annotated
        qc.append(dict(patient=patient, raw_barcodes=len(meta), author_annotations=author_annotation_rows,
                       ambiguous_annotation_barcodes_excluded=len(duplicated_keys),
                       annotations_matched=int(meta.author_annotated.sum()), qc_pass=int(meta.qc_pass.sum()),
                       included=int(meta.analysis_included.sum()), genes_in_matrix=counts.shape[0],
                       median_counts=float(np.median(library)), median_percent_mt=float(np.nanmedian(mtpct))))
        if not set(ann.key).issubset(set(keys)):
            raise ValueError("Some author annotations are absent from the raw count matrix")
        meta.to_csv(out / f"{patient}_qc_all_barcodes.csv.gz", index=False)
        keep = meta.analysis_included.to_numpy()
        meta = meta.loc[keep].reset_index(drop=True)
        counts = counts[:, keep]
        # Sum duplicate symbols once for reproducible gene-set coverage.
        genes, inverse = np.unique(symbols, return_inverse=True)
        mapping = sparse.coo_matrix((np.ones(len(symbols)), (inverse, np.arange(len(symbols)))), shape=(len(genes),len(symbols))).tocsr()
        counts = (mapping @ counts).tocsr()
        features.assign(gene_symbol=symbols).to_csv(out / f"{patient}_feature_map.csv.gz", index=False)
        covered = [g for g in signature if g in genes]
        coverage += [dict(patient=patient, gene=g, present=g in genes, used_in_signature=g in covered,
                          exclusion_reason=PRIOR_EXCLUSIONS.get(g,"")) for g in original_signature]
        if len(covered) / len(signature) < 0.8:
            raise ValueError("Less than 80% substrate-gene coverage")
        cp10k = counts.multiply(10000 / meta.total_counts.to_numpy()).tocsr()
        # Full-transcriptome reference: first average cells within each patient,
        # then equal-weight available independent patients for each author type.
        # The author's singular/plural MTC labels are explicitly harmonized.
        ref_labels = meta.author_celltype.replace({"MTCs":"MTC"})
        ref_data = {}
        for celltype, indexes in ref_labels.groupby(ref_labels).groups.items():
            ix = np.asarray(list(indexes))
            reference_counts.append(dict(patient=patient,author_cell_type=celltype,n_cells=len(ix)))
            ref_data[celltype] = np.asarray(cp10k[:,ix].mean(axis=1)).ravel()
        frame = pd.DataFrame(ref_data,index=pd.Index(genes,name="gene"))
        frame.to_csv(out/f"{patient}_author_cell_type_mean_CP10K.tsv.gz",sep="\t")
        reference_frames.append(frame)
        norm = cp10k.copy()
        norm.data = np.log1p(norm.data)
        matched, meanlog, controls = gene_set_score(norm, genes, signature)
        macro_score, _, macro_controls = gene_set_score(norm, genes, macro)
        top, pct = rank_scores(counts, genes, signature)
        meta["substrate110_matched_control_score"] = matched
        meta["substrate110_mean_logCP10K"] = meanlog
        meta["substrate110_rank_recovery_1500"] = top
        meta["substrate110_mean_rank_percentile"] = pct
        meta["macrophage7_matched_control_score"] = macro_score
        meta["broad_celltype"] = meta.author_celltype.map(broad_label)
        meta["tumor_module_state"] = "not_tumor"
        tumor = meta.broad_celltype == "Tumor_author_MTC"
        threshold = np.median(top[tumor]) if tumor.any() else np.nan
        meta.loc[tumor, "tumor_module_state"] = np.where(top[tumor] > threshold, "Tumor_substrate_high", "Tumor_substrate_low")
        # Operational within-patient median state, explicitly NOT malignancy call.
        for gene in ["SPP1", "MDK", "NCL", "CD44", "EPCAM", "CD68", "P2RY12", "TMEM119"]:
            ix = np.flatnonzero(genes == gene)
            meta[f"{gene}_logCP10K"] = norm[ix[0]].toarray().ravel() if len(ix) else np.nan
            meta[f"{gene}_detected"] = (counts[ix[0]].toarray().ravel() > 0) if len(ix) else False
        meta.to_csv(out / f"{patient}_cell_scores.csv.gz", index=False)
        pd.Series(genes[controls], name="control_gene").to_csv(out / f"{patient}_substrate_control_genes.csv", index=False)
        for group, indexes in meta.groupby("broad_celltype").indices.items():
            ix = np.asarray(indexes)
            sums = np.asarray(counts[:, ix].sum(axis=1)).ravel()
            df = pd.DataFrame(dict(gene=genes, raw_pseudobulk_count=sums, patient=patient, author_compartment=group, n_cells=len(ix)))
            pseudobulk.append(df[df.gene.isin(signature + macro + ["MDK", "NCL", "CD44"])])
            for gene in macro + ["MDK", "NCL", "CD44", "EPCAM", "P2RY12", "TMEM119"]:
                gi = np.flatnonzero(genes == gene)
                if len(gi):
                    geneprofiles.append(dict(patient=patient, compartment=group, gene=gene, n_cells=len(ix),
                                             fraction_detected=float(np.mean(counts[gi[0], ix].toarray().ravel() > 0)),
                                             mean_logCP10K=float(norm[gi[0], ix].mean())))
        # Expression products are candidate LR evidence. They are NOT CellChat
        # probabilities, physical signaling direction or a biochemical assay.
        meta["lr_group"] = meta.broad_celltype
        meta.loc[tumor,"lr_group"] = meta.loc[tumor,"tumor_module_state"]
        groups = [g for g in ["Tumor_substrate_high","Tumor_substrate_low","Macrophage_author_MAM"] if (meta.lr_group==g).sum()>=20]
        for ligand, receptor in [("MDK","NCL"),("SPP1","CD44")]:
            for source in groups:
                for target in groups:
                    lv = meta.loc[meta.lr_group==source,f"{ligand}_logCP10K"].mean()
                    rv = meta.loc[meta.lr_group==target,f"{receptor}_logCP10K"].mean()
                    lr_rows.append(dict(patient=patient, ligand=ligand,receptor=receptor,source=source,target=target,
                                        mean_log_expression_product=float(lv*rv),
                                        interpretation="descriptive ligand-receptor expression product; NOT CellChat probability"))
        allcells.append(meta)
        print(f"{patient}: {len(barcodes)} raw -> {len(meta)} author-annotated QC-pass cells; {len(covered)}/{len(signature)} substrate genes", flush=True)
        del counts,norm,mapping,cp10k
    allmeta = pd.concat(allcells, ignore_index=True)
    pd.DataFrame(qc).to_csv(out / "sample_qc.csv", index=False)
    pd.DataFrame(coverage).to_csv(out / "substrate_coverage.csv", index=False)
    pd.DataFrame(manifests).to_csv(data / "download_manifest.csv", index=False)
    pd.concat(pseudobulk,ignore_index=True).to_csv(out / "patient_compartment_pseudobulk_panel.csv.gz", index=False)
    pd.DataFrame(geneprofiles).to_csv(out / "patient_compartment_marker_profiles.csv", index=False)
    pd.DataFrame(lr_rows).to_csv(out / "descriptive_lr_expression_products.csv", index=False)
    reference = pd.concat(reference_frames).groupby(level=0).mean()
    reference.to_csv(out/"author_cell_type_mean_CP10K.tsv.gz",sep="\t")
    reference_count_df=pd.DataFrame(reference_counts)
    reference_count_df.to_csv(out/"author_cell_type_patient_cellcounts.csv",index=False)
    reference_count_df.groupby("author_cell_type").agg(n_available_patients=("patient","nunique"),
        total_cells=("n_cells","sum")).to_csv(out/"author_cell_type_reference_donors.csv")
    groupcols = ["patient", "broad_celltype"]
    summary = allmeta.groupby(groupcols).agg(n_cells=("barcode","size"),
        mean_substrate_module=("substrate110_matched_control_score","mean"),
        mean_rank_recovery=("substrate110_rank_recovery_1500","mean"),
        spp1_fraction=("SPP1_detected","mean"), mean_spp1=("SPP1_logCP10K","mean"),
        median_genes=("n_genes","median"), median_counts=("total_counts","median")).reset_index()
    summary["patient_fraction"] = summary.n_cells/summary.groupby("patient").n_cells.transform("sum")
    summary.to_csv(out / "patient_celltype_summary.csv", index=False)
    states = allmeta[allmeta.tumor_module_state!="not_tumor"].groupby(["patient","tumor_module_state"]).agg(
        n_cells=("barcode","size"), mean_substrate_module=("substrate110_matched_control_score","mean"),
        mean_rank_recovery=("substrate110_rank_recovery_1500","mean")).reset_index()
    states.to_csv(out / "tumor_module_states_descriptive.csv", index=False)
    # Each marker is summarized within each independent patient. No cell-level P values.
    plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False})
    fig, axes = plt.subplots(1,3,figsize=(15,4.8),layout="constrained")
    comp=summary.pivot(index="patient",columns="broad_celltype",values="patient_fraction").fillna(0)
    comp.plot.bar(stacked=True,ax=axes[0],color=SOFT_PALETTE,rot=0)
    axes[0].set(title="Author cell compartments after QC",ylabel="Fraction of retained cells",xlabel="Patient")
    axes[0].legend(fontsize=6,loc="upper left",bbox_to_anchor=(1.0,1))
    for patient, ss in summary.groupby("patient"):
        axes[1].scatter(ss.mean_rank_recovery, ss.broad_celltype, label=patient,s=25)
        axes[2].scatter(ss.spp1_fraction,ss.broad_celltype,label=patient,s=25)
    axes[1].set(title="Prior-substrate rank recovery",xlabel="Mean expression rank score",ylabel="Author compartment")
    axes[2].set(title="SPP1 detection by compartment",xlabel="Fraction of cells with SPP1 UMI > 0",ylabel="")
    axes[2].legend(fontsize=7)
    save_figure(fig,out / "bcbm_single_cell_overview.png")
    plt.close(fig)
    info = dict(series="GSE186344",patients=3,included_cells=int(len(allmeta)),
        time_utc=datetime.now(timezone.utc).isoformat(),python=sys.version,
        packages={p:md.version(p) for p in ["numpy","pandas","scipy","matplotlib"]},
        parameters=vars(args),signature="Published 110 prior substrates, with ambiguous TAZ excluded before scoring",
        original_prior_size=len(original_signature),active_prior_size=len(signature),
        excluded_ambiguous_symbols=PRIOR_EXCLUSIONS,
        normalization="log1p(10000*UMI/full_gene_library_total)",
        cell_annotation="original authors MTC/MTCs; no new CNV malignancy claims",
        limitations=["3 patients only; no primary-tumor controls or clinical endpoints",
            "110-substrate unweighted module is not the trained 15-gene Cox AIScore or acetylation measurement",
            "Rank scores are transparent adaptations, not claimed as five published packages",
            "Within-patient median only defines relative module states; it does not identify malignant cells",
            "No batch-integrated clustering, CNV rerun, CellChat, physical spatial inference or WSI validation was performed",
            "SPP1 detection and LR expression products are descriptive evidence only; no cells used as independent patient replicates"])
    (out / "run_metadata.json").write_text(json.dumps(info,ensure_ascii=False,indent=2),encoding="utf-8")
    print(summary.to_string(index=False),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root")
    p.add_argument("--data")
    p.add_argument("--out")
    p.add_argument("--substrates")
    p.add_argument("--min-genes",type=int,default=200)
    p.add_argument("--min-counts",type=int,default=500)
    p.add_argument("--max-mt",type=float,default=20.0)
    analyse(p.parse_args())
