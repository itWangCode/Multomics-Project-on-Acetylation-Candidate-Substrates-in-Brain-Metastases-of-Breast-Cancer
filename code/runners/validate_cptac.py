"""Reanalyze supplied CPTAC matrices using sample-matched RNA/protein pairs.

These are cancer background cohorts, not BCBM proteomics. Input values are
already normalized ratios; no additional log transformation is applied.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/methodology/src"))
from acetylomics.pipeline import KAT,KDAC
from acetylomics.stats import bh
from acetylomics.io import write_json,sha256
from acetylomics.plotting import apply_style,save_figure,SOFT_PALETTE


def read(path):
    frame=pd.read_csv(path,sep="\t",index_col=0)
    if frame.columns.has_duplicates:raise ValueError("Duplicate sample labels")
    return frame.groupby(level=0).median()


def main():
    apply_style()
    data=ROOT/"data/proteomics/CPTAC";out=ROOT/"results/background/CPTAC"
    out.mkdir(parents=True,exist_ok=True);rows=[];cohorts=[];files=[]
    for name in ("BRCA","COAD","GBM","HNSC","KIRC","LUAD","LUSC","OV","PAAD","UCEC"):
        f1,f2=data/f"{name}_rna.cct",data/f"{name}_proteome.cct"
        r,p=read(f1),read(f2)
        selection="exact ID intersection"
        rlabel=any("||" in s for s in r.columns);plabel=any("||" in s for s in p.columns)
        if rlabel!=plabel:
            labelled=r if rlabel else p
            # Labelled tumour measurements may match unlabelled RNA IDs exactly.
            # Exclude normal before stripping, to avoid collapsing tissue types.
            labelled=labelled[[s for s in labelled.columns if s.endswith("||Tumor")]].copy()
            labelled.columns=[s.split("||")[0] for s in labelled.columns]
            if labelled.columns.has_duplicates:raise ValueError("Ambiguous tumour ID mapping")
            if rlabel:r=labelled
            else:p=labelled
            selection="explicit tumour measurements only; suffix stripped to match unlabelled other modality"
        ids=sorted(set(r.columns)&set(p.columns))
        tumour=[s for s in ids if s.endswith("||Tumor")]
        used=tumour if tumour else ids
        if len(used)<10:raise ValueError(f"Insufficient matched samples: {name}")
        genes=set(r.index)&set(p.index)
        available=sorted(genes&set(KAT+KDAC))
        for g in available:
            a,b=r.loc[g,used].to_numpy(float),p.loc[g,used].to_numpy(float)
            valid=np.isfinite(a)&np.isfinite(b)
            if valid.sum()>=10 and min(np.std(a[valid]),np.std(b[valid]))>0:
                rho,pv=stats.spearmanr(a[valid],b[valid])
                rows.append({"cohort":name,"gene":g,"n_matched":int(valid.sum()),"spearman_rho":float(rho),"p_value":float(pv)})
        cohorts.append({"cohort":name,"samples_matched":len(ids),"samples_used":len(used),
            "sample_selection":"explicit ||Tumor only" if tumour else selection,
            "matched_genes":len(genes),"enzymes_available":len(available)})
        files.extend({"file":str(f.relative_to(ROOT)),"sha256":sha256(f)} for f in (f1,f2))
    table=pd.DataFrame(rows);table["fdr_all_cohort_enzyme_tests"]=bh(table.p_value)
    table.to_csv(out/"enzyme_RNA_protein_correlations.tsv",sep="\t",index=False)
    pd.DataFrame(cohorts).to_csv(out/"sample_matching.tsv",sep="\t",index=False)
    brca=table[table.cohort=="BRCA"].sort_values("spearman_rho")
    fig,ax=plt.subplots(figsize=(8,8))
    ax.barh(brca.gene,brca.spearman_rho,color=np.where(brca.fdr_all_cohort_enzyme_tests<.05,SOFT_PALETTE[0],"#CBD4D7"))
    ax.axvline(0,c="gray",lw=.7);ax.set(xlabel="Spearman RNA-protein correlation (matched sample IDs)",title="CPTAC BRCA background: acetylation enzymes")
    fig.tight_layout();save_figure(fig,out/"BRCA_RNA_protein.png");plt.close(fig)
    summary={"cohorts":cohorts,"tests":len(table),"BRCA_enzymes":len(brca),"BRCA_median_rho":float(brca.spearman_rho.median()),
        "interpretation":"matched RNA/protein concordance in supplied primary-cancer background; not brain-metastasis validation or acetyl-proteomics",
        "provenance_limitation":"supplied normalized cct files; original download metadata not present, original upstream processing not independently reconstructed",
        "files":files}
    write_json(out/"summary.json",summary);print({k:v for k,v in summary.items() if k not in ("files","cohorts")})


if __name__=="__main__":main()
