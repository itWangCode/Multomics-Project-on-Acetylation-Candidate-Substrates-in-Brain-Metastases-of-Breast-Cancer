"""Sparse Visium proof-of-concept with native coordinates and exploratory spatial nulls."""
from __future__ import annotations
from pathlib import Path
import io
import json
import tarfile
import numpy as np
import pandas as pd
import h5py
from scipy import sparse, stats
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
from .io import sha256, write_json
from .stats import bh
from .identifiers import active_prior, PRIOR_EXCLUSIONS
from .plotting import apply_style,save_figure,SOFT_SEQUENTIAL


def moran(z, graph):
    z=np.asarray(z,dtype=float)-np.mean(z)
    if z@z==0:raise ValueError("Constant spatial variable")
    return len(z)/graph.sum() * (z@(graph@z))/(z@z)


def sparse_percentile_module(counts, target_indices):
    """Exact dense-rank equivalent without densifying all genes and spots."""
    x=counts.tocsc(copy=True)
    x.sum_duplicates();x.eliminate_zeros();x.sort_indices()
    if not np.isfinite(x.data).all() or (x.data<0).any():raise ValueError("Invalid module counts")
    indices=np.asarray(target_indices,dtype=int)
    if not len(indices) or len(set(indices))!=len(indices) or indices.min()<0 or indices.max()>=x.shape[0]:
        raise ValueError("Unique module row indices required")
    targets=set(indices);score=np.zeros(x.shape[1])
    for col in range(x.shape[1]):
        start,end=x.indptr[col:col+2];ix=x.indices[start:end];values=x.data[start:end]
        zeros=x.shape[0]-len(ix);zero_rank=(zeros+1)/2
        total_rank=len(indices)*zero_rank
        for gene_ix,rank in zip(ix,stats.rankdata(values,method="average")+zeros):
            if gene_ix in targets:total_rank+=rank-zero_rank
        score[col]=total_rank/(len(indices)*x.shape[0])
    return score


def run(root, data_relative="data/spatial/bcbm/GSE179572", results_relative="results/bcbm/spatial", substrate_relative="data/references/derived/substrates_110.csv",seed=20261115):
    apply_style()
    root=Path(root);data=root/data_relative;out=root/results_relative
    out.mkdir(parents=True,exist_ok=True)
    h5=data/"GSM5420753_filtered_feature_bc_matrix.h5";archive=data/"GSM5420753_spatial.tar.gz"
    sample_record=(data/"GSM5420753_family.soft").read_text(encoding="utf-8")
    if "primary tumor: breast carcinoma" not in sample_record or "Homo sapiens" not in sample_record:
        raise ValueError("Unverified tissue origin")
    with h5py.File(h5,"r") as f:
        a=f["matrix"]
        x=sparse.csc_matrix((a["data"][:],a["indices"][:],a["indptr"][:]),shape=tuple(a["shape"][:]))
        genes=np.array([s.decode() for s in a["features/name"][:]])
        barcodes=np.array([s.decode() for s in a["barcodes"][:]])
        feature_type=np.array([s.decode() for s in a["features/feature_type"][:]]) if "feature_type" in a["features"] else np.repeat("Gene Expression",len(genes))
    input_features=len(genes)
    is_rna=feature_type=="Gene Expression"
    x=x[is_rna,:].tocsc();genes=genes[is_rna]
    if not len(genes):raise ValueError("No Gene Expression features in input")
    # Gene-level module ranks and detected genes must not count duplicate rows
    # or explicit stored zeros as separate biological genes.
    unique_genes,inverse=np.unique(genes,return_inverse=True)
    duplicate_symbol_rows=len(genes)-len(unique_genes)
    if duplicate_symbol_rows:
        aggregate=sparse.csr_matrix((np.ones(len(genes)),(inverse,np.arange(len(genes)))),shape=(len(unique_genes),len(genes)))
        x=(aggregate@x).tocsc();genes=unique_genes
    x.sum_duplicates();x.eliminate_zeros();x.sort_indices()
    if (x.data<0).any() or not np.allclose(x.data,np.round(x.data)):
        raise ValueError("Expected nonnegative counts")
    with tarfile.open(archive,"r:gz") as t:
        # Read named members only; never extract arbitrary paths.
        position=pd.read_csv(t.extractfile("spatial/tissue_positions_list.csv"),header=None,
            names=["barcode","in_tissue","array_row","array_col","px_row_fullres","px_col_fullres"],index_col=0)
        scale=json.load(t.extractfile("spatial/scalefactors_json.json"))
        histology=np.array(Image.open(io.BytesIO(t.extractfile("spatial/tissue_lowres_image.png").read())))
    if position.index.has_duplicates or len(set(barcodes)&set(position.index))!=len(barcodes):
        raise ValueError("Missing or duplicated spatial coordinates")
    position=position.loc[barcodes].copy()
    totals=np.asarray(x.sum(axis=0)).ravel().astype(float)
    detected=np.diff(x.indptr)
    mitochondrial=np.char.startswith(genes.astype(str),"MT-")
    pctmt=100*np.asarray(x[mitochondrial,:].sum(axis=0)).ravel()/np.maximum(totals,1)
    keep=(detected>=200)&(totals>=500)&(position.in_tissue.to_numpy()==1)
    if keep.sum()<3:raise ValueError("At least three tissue spots must pass QC")
    qc=position.assign(total_counts=totals,n_genes=detected,pct_mito=pctmt,pass_qc=keep)
    qc.to_csv(out/"spot_qc_all.tsv",sep="\t")
    x=x[:,keep];gpos=position.loc[keep].copy();totals=totals[keep]
    # Sparse counts are ranked within each spot, including the tied zero genes.
    original_target=pd.read_csv(root/substrate_relative).iloc[:,0].tolist()
    target=active_prior(original_target)
    index={gene:np.flatnonzero(genes==gene) for gene in set(target+["SPP1","CD44","MDK","NCL","PTPRC","EPCAM","CD68","CD163"]) if gene in genes}
    if "SPP1" not in index:raise ValueError("SPP1 absent; requested spatial sensitivity cannot be evaluated")
    if any(len(v)>1 for v in index.values()):raise ValueError("Duplicate gene symbols need explicit count aggregation")
    present=[g for g in target if g in index]
    if len(present)<.8*len(target):raise ValueError("Insufficient substrate coverage")
    target_idx=np.array([index[g][0] for g in present])
    score=sparse_percentile_module(x,target_idx)
    gpos["substrate_rank_score"]=score
    marker_expression={f"{gene}_logCP10K":np.log1p(x[index[gene][0],:].toarray().ravel()/totals*10000) for gene in index}
    gpos=pd.concat([gpos,pd.DataFrame(marker_expression,index=gpos.index)],axis=1)
    # Explicitly account for library complexity; this is sensitivity, not cell deconvolution.
    design=np.column_stack([np.ones(len(score)),np.log1p(totals),np.log1p(detected[keep])])
    for name in ("substrate_rank_score","SPP1_logCP10K"):
        values=gpos[name].to_numpy()
        gpos[name+"_qc_residual"]=values-design@np.linalg.lstsq(design,values,rcond=None)[0]
    xy=gpos[["px_col_fullres","px_row_fullres"]].to_numpy()
    tree=cKDTree(xy);dist,_=tree.query(xy,k=2);spacing=float(np.median(dist[:,1]))
    pairs=tree.query_pairs(spacing*1.2,output_type="ndarray")
    row=np.r_[pairs[:,0],pairs[:,1]];col=np.r_[pairs[:,1],pairs[:,0]]
    graph=sparse.csr_matrix((np.ones(len(row)),(row,col)),shape=(len(score),len(score)))
    if not len(pairs):raise ValueError("No spatial neighbors at the prespecified distance")
    rng=np.random.default_rng(seed);tests=[]
    for name in ("substrate_rank_score_qc_residual","SPP1_logCP10K_qc_residual"):
        values=gpos[name].to_numpy();observed=float(moran(values,graph));expect=-1/(len(values)-1)
        null=np.array([moran(rng.permutation(values),graph) for _ in range(999)])
        p=float((1+np.sum(abs(null-expect)>=abs(observed-expect)))/1000)
        tests.append({"variable":name,"Moran_I":observed,"permutation_p":p,"n_permutations":999})
    tests=pd.DataFrame(tests);tests["fdr_two_tests"]=bh(tests.permutation_p)
    tests.to_csv(out/"spatial_autocorrelation.tsv",sep="\t",index=False)
    correlation=float(stats.spearmanr(score,gpos.SPP1_logCP10K).statistic)
    residual_rho=float(stats.spearmanr(gpos.substrate_rank_score_qc_residual,gpos.SPP1_logCP10K_qc_residual).statistic)
    gpos.to_csv(out/"spot_scores_and_coordinates.tsv.gz",sep="\t",compression="gzip")
    fig,axs=plt.subplots(1,3,figsize=(15,5))
    sf=scale["tissue_lowres_scalef"]
    px=gpos.px_col_fullres*sf;py=gpos.px_row_fullres*sf
    for ax in axs:ax.imshow(histology);ax.set_axis_off()
    axs[0].set_title("H&E: human BCBM patient 26")
    for ax,name,title in zip(axs[1:],["substrate_rank_score","SPP1_logCP10K"],["Substrate expression module","SPP1 expression (mixed-cell spots)"]):
        v=gpos[name];lo,hi=np.quantile(v,[.02,.98])
        obj=ax.scatter(px,py,c=v,s=5,cmap=SOFT_SEQUENTIAL,vmin=lo,vmax=hi,alpha=.7,linewidths=0)
        ax.set_title(title);fig.colorbar(obj,ax=ax,shrink=.7,pad=.01)
    fig.tight_layout();save_figure(fig,out/"spatial_histology_modules.png");plt.close(fig)
    summary={"dataset":"GSE179572","sample":"GSM5420753","patient":"26","organism":"Homo sapiens","primary_tumor":"breast carcinoma",
        "biological_patients":1,"spots_before_qc":len(barcodes),"spots_after_qc":int(keep.sum()),"features":len(genes),
        "input_h5_features":input_features,"duplicate_symbol_rows_aggregated":duplicate_symbol_rows,
        "count_processing":"Gene Expression only; sum duplicate gene symbols; canonical sparse zeros removed before library/QC/ranks",
        "substrates_available":len(present),"original_prior_size":len(original_target),"active_prior_size":len(target),
        "excluded_ambiguous_symbols":PRIOR_EXCLUSIONS,
        "qc":"in_tissue=1, >=200 genes and >=500 UMI; mitochondrial percentage recorded",
        "coordinate_scale":"full-resolution pixel coordinates; multiplied once by tissue_lowres_scalef for histology overlay",
        "graph_edges_undirected":len(pairs),"graph_radius_fullres_pixels":spacing*1.2,
        "descriptive_spearman_module_SPP1":correlation,"descriptive_spearman_qc_residuals":residual_rho,
        "limitations":["Single patient proof of concept; spots are not independent patients",
        "No CNV-based malignancy call or cell-type deconvolution; expression does not prove macrophage abundance",
        "No ligand-receptor direction inferred from coexpression; no COMMOT substitute",
        "Moran permutation null tests within-slide autocorrelation only; does not validate population-level niches"],
        "sha256":{p.name:sha256(p) for p in (h5,archive,data/"GSM5420753_family.soft")}}
    write_json(out/"summary.json",summary)
    print(json.dumps(summary,ensure_ascii=False,indent=2))
    return summary
