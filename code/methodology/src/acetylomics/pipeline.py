"""Configuration-driven execution of supported bulk modules."""
from __future__ import annotations
from .identifiers import active_prior, PRIOR_EXCLUSIONS
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys
import zipfile
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.cluster import KMeans, AgglomerativeClustering
from sklearn.metrics import silhouette_score, roc_curve, roc_auc_score
from sklearn.preprocessing import StandardScaler
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .io import read_series, read_annotation, gene_expression, write_json, sha256, environment, pair_columns
from .stats import differential, percentile_expression, rank_module, bh, ora
from .models import nested_paired_classifier, binary_metrics
from .plotting import apply_style,save_figure,SOFT_PALETTE,SOFT_SEQUENTIAL

KAT = "KAT2A KAT2B CREBBP EP300 KAT5 KAT6A KAT6B KAT7 KAT8 CLOCK KAT14 ESCO1 ESCO2 HAT1 ATAT1".split()
KDAC = "HDAC1 HDAC2 HDAC3 HDAC4 HDAC5 HDAC6 HDAC7 HDAC8 HDAC9 HDAC10 HDAC11 SIRT1 SIRT2 SIRT3 SIRT4 SIRT5 SIRT6 SIRT7".split()


def load_cohort(root, cfg, processed, tables):
    probes, original_meta = read_series(root / cfg["matrix"])
    samples = pd.read_csv(root / cfg["samples"], sep="\t", dtype=str, keep_default_na=False)
    required = {"sample_id", "patient_id", "group"}
    if not required.issubset(samples):
        raise ValueError(f"Sample sheet missing required columns: {required - set(samples)}")
    for field in ("sample_id", "patient_id", "group"):
        if samples[field].astype(str).str.strip().eq("").any():
            raise ValueError(f"Missing {field} in {cfg['id']}")
    if samples.sample_id.duplicated().any():
        raise ValueError("Duplicate sample sheet identifiers")
    samples = samples.set_index("sample_id", drop=False)
    samples["group_raw"]=samples["group"]
    samples["group"]=samples["group"].replace({"primary_breast":"primary"})
    if not samples.group.isin(["primary", "brain_metastasis"]).all():
        raise ValueError(f"Unexpected binary group labels in {cfg['id']}: {samples.group.unique().tolist()}")
    if "pair_id" not in samples:
        samples["pair_id"] = ""
    if not cfg.get("paired") and samples.patient_id.duplicated().any():
        raise ValueError(f"Unpaired cohort {cfg['id']} contains repeated patients")
    if set(probes.columns) != set(samples.index):
        raise ValueError(f"Sample sheet does not match {cfg['id']}")
    samples = samples.loc[probes.columns]
    genes = gene_expression(probes, read_annotation(root / cfg["annotation"]), cfg["scale"])
    if cfg.get("paired"):
        pair_columns(samples)
    genes.to_csv(processed / f"{cfg['id']}_gene_log2.tsv.gz", sep="\t", compression="gzip")
    original_meta.to_csv(tables / f"{cfg['id']}_original_metadata.tsv", sep="\t", index=False)
    audit = {"cohort": cfg["id"], "n_probes": len(probes), "n_genes": len(genes), "samples": len(samples),
        "group_counts": samples.group.value_counts().to_dict(), "input_scale": cfg["scale"],
        "processing_evidence": cfg["scale_evidence"], "processing": "ambiguous annotations dropped; median of log2 probes per gene",
        "log2_quantiles": np.quantile(genes.to_numpy(), [0, .01, .5, .99, 1]).tolist(),
        "matrix_sha256": sha256(root / cfg["matrix"]), "annotation_sha256": sha256(root / cfg["annotation"]),
        "samples_sha256": sha256(root / cfg["samples"])}
    return genes, samples, audit


def pathways_from_zip(path):
    with zipfile.ZipFile(path) as z:
        corrupt = z.testzip()
        if corrupt is not None:
            raise ValueError(f"Corrupt pathway archive member: {corrupt}")
        content = z.read("ReactomePathways.gmt").decode("utf-8")
    pathways = {}
    for line in content.splitlines():
        fields = line.split("\t")
        if len(fields) > 2 and fields[1].startswith("R-HSA-"):
            pathways[f"{fields[0]} [{fields[1]}]"] = fields[2:]
    return pathways


def consensus_subtypes(features, samples, out, figures, seed):
    """Exploratory k=2,3,4, independent of phenotype or survival outcomes."""
    x = StandardScaler().fit_transform(features)
    rng = np.random.default_rng(seed)
    rows = []
    for k in (2,3,4):
        n = len(x)
        if n <= k:
            continue
        seen, same = np.zeros((n,n)), np.zeros((n,n))
        for iteration in range(100):
            ix = rng.choice(n, max(k+1, int(.8*n)), replace=False)
            labels = KMeans(k, n_init=10, random_state=seed+iteration).fit_predict(x[ix])
            seen[np.ix_(ix,ix)] += 1
            same[np.ix_(ix,ix)] += labels[:,None] == labels[None,:]
        cons = np.divide(same, seen, out=np.zeros_like(same), where=seen>0)
        # Final subtype membership must be derived from the consensus matrix,
        # not a separate ordinary KMeans fit on the original expression.
        distance = np.clip(1 - cons, 0, 1)
        np.fill_diagonal(distance, 0)
        final = AgglomerativeClustering(n_clusters=k, metric="precomputed", linkage="average").fit_predict(distance)
        pd.DataFrame(cons, index=samples.index, columns=samples.index).to_csv(out/f"consensus_k{k}.tsv", sep="\t")
        pd.DataFrame({"sample_id": samples.index, "cluster": final+1}).to_csv(out/f"subtypes_k{k}.tsv",sep="\t",index=False)
        upper = cons[np.triu_indices(n,1)]
        rows.append({"k": k, "PAC_0.1_0.9": float(np.mean((upper>.1)&(upper<.9))),
                     "silhouette": float(silhouette_score(distance, final, metric="precomputed")),
                     "assignment": "average-linkage hierarchical clustering of 1-consensus",
                     "selection": "no outcome-based k selection"})
        if k == 2:
            fig, ax = plt.subplots(figsize=(6,5))
            im=ax.pcolormesh(cons,vmin=0,vmax=1,cmap=SOFT_SEQUENTIAL,shading="flat",rasterized=False)
            ax.invert_yaxis();ax.set_aspect("equal")
            ax.set(title="Exploratory substrate consensus (k=2)",xlabel="Sample",ylabel="Sample")
            fig.colorbar(im,ax=ax,label="Co-clustering fraction"); fig.tight_layout(); save_figure(fig,figures/"consensus_k2.png"); plt.close(fig)
    pd.DataFrame(rows).to_csv(out/"subtype_stability.tsv",sep="\t",index=False)


def figures_for_bulk(de, scores, samples, predictions, metrics, out):
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False})
    fig, axs = plt.subplots(1,2,figsize=(12,4.5))
    for ax,(name,d) in zip(axs,de.items()):
        x=d.log2FC_BM_minus_primary.to_numpy(); y=-np.log10(np.maximum(d.fdr_genome.to_numpy(),1e-300))
        ax.scatter(x,y,c=np.where(d.fdr_genome<.05,SOFT_PALETTE[1],SOFT_PALETTE[0]),s=6,alpha=.6)
        ax.axhline(-np.log10(.05),ls="--",c="gray"); ax.axvline(0,lw=.5,c="gray")
        ax.set(title=name,xlabel="log2 expression difference: BM - primary",ylabel="-log10 genome-wide BH FDR")
    fig.tight_layout();save_figure(fig,out/"differential_expression.png");plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(11,4.5))
    for ax,(name,s) in zip(axs,scores.items()):
        sm=samples[name]; neg,pos=[s.loc[sm.group==g,"substrate_rank_score"].values for g in ("primary","brain_metastasis")]
        boxes=ax.boxplot([neg,pos],tick_labels=["Primary","Brain metastasis"],widths=.45,patch_artist=True,
            medianprops={"color":"#4F595D"},boxprops={"edgecolor":"#7C8588"},whiskerprops={"color":"#7C8588"},capprops={"color":"#7C8588"})
        for patch,color in zip(boxes["boxes"],SOFT_PALETTE):patch.set_facecolor(color);patch.set_alpha(.55)
        if sm.pair_id.astype(str).str.len().gt(0).all() and sm.pair_id.nunique()<len(sm):
            a,b=pair_columns(sm)
            for v1,v2 in zip(s.loc[a,"substrate_rank_score"],s.loc[b,"substrate_rank_score"]):
                ax.plot([1,2],[v1,v2],c="gray",alpha=.5,lw=.7)
        ax.set(title=name,ylabel="Prior-substrate mean percentile rank")
    fig.tight_layout();save_figure(fig,out/"substrate_module.png");plt.close(fig)
    fig,ax=plt.subplots(figsize=(6,5))
    for name,p in predictions.items():
        fpr,tpr,_=roc_curve(p.label,p.prediction)
        ax.plot(fpr,tpr,label=f"{name}: AUC {metrics[name]['auc']:.3f}")
    ax.plot([0,1],[0,1],ls="--",c="gray");ax.set(xlabel="False positive rate",ylabel="True positive rate",title="Tissue classifier (not future BM risk)");ax.legend(fontsize=8)
    fig.tight_layout();save_figure(fig,out/"classifier_roc.png");plt.close(fig)


def _run(config_path):
    apply_style()
    cp=Path(config_path).resolve();cfg=json.loads(cp.read_text(encoding="utf-8"))
    root=(cp.parent/cfg.get("root","..")).resolve();seed=cfg.get("seed",20261115)
    out=root/cfg["results"];processed=root/cfg["processed"]
    tables,figures,models=[out/p for p in ("tables","figures","models")]
    for p in (out,processed,tables,figures,models):p.mkdir(parents=True,exist_ok=True)
    write_json(out/"run_status.json",{"state":"running","started_utc":datetime.now(timezone.utc).isoformat()})
    data,samples,audit={},{},[]
    for cohort in cfg["cohorts"]:
        expr,sm,qc=load_cohort(root,cohort,processed,tables)
        data[cohort["id"]],samples[cohort["id"]]=expr,sm;audit.append(qc)
    discovery,external=cfg["discovery"],cfg["external"]
    if discovery == external or len(data) != len(cfg["cohorts"]):
        raise ValueError("Discovery/external roles and cohort identifiers must be distinct")
    if set(samples[discovery].sample_id) & set(samples[external].sample_id):
        raise ValueError("Discovery and external cohorts contain overlapping GEO samples")
    # Shared universe depends only on GPL annotations and complete measured identifiers, not outcomes.
    universe=sorted(set(data[discovery].index)&set(data[external].index))
    if len(universe)<5000:raise ValueError("Insufficient shared background genes")
    pd.Series(universe,name="gene").to_csv(models/"rank_universe.tsv",sep="\t",index=False)
    original_substrate=pd.read_csv(root/cfg["substrates"]).iloc[:,0].dropna().astype(str).tolist()
    substrate=active_prior(original_substrate)
    signature=sorted(set(substrate)&set(universe))
    if len(signature)/len(set(substrate))<.8:raise ValueError("Signature cross-platform coverage <80%")
    pd.DataFrame({"gene":original_substrate,"measured_in_both":[g in universe for g in original_substrate],
        "used_in_signature":[g in signature for g in original_substrate],
        "exclusion_reason":[PRIOR_EXCLUSIONS.get(g,"") for g in original_substrate]}).to_csv(tables/"signature_coverage.tsv",sep="\t",index=False)
    de,ranks,scores={},{},{}
    for cohort in cfg["cohorts"]:
        name=cohort["id"];sm=samples[name]
        d=differential(data[name],sm,cohort["paired"])
        d["is_prior_substrate"]=d.gene.isin(substrate);d["is_enzyme"]=d.gene.isin(KAT+KDAC)
        prior=d.is_prior_substrate;d.loc[prior,"fdr_substrate_family"]=bh(d.loc[prior,"p_value"])
        enzyme=d.is_enzyme;d.loc[enzyme,"fdr_enzyme_family"]=bh(d.loc[enzyme,"p_value"])
        d.to_csv(tables/f"{name}_DE.tsv",sep="\t",index=False);de[name]=d
        ranks[name]=percentile_expression(data[name],universe)
        module,_=rank_module(ranks[name],signature)
        kat,kat_genes=rank_module(ranks[name],KAT,min_coverage=.6)
        kdac,kdac_genes=rank_module(ranks[name],KDAC,min_coverage=.6)
        sc=pd.DataFrame({"substrate_rank_score":module,"KAT_rank_score":kat,"KDAC_rank_score":kdac})
        sc.index.name="sample_id";sc=sc.join(sm.drop(columns="sample_id"))
        sc.to_csv(tables/f"{name}_module_scores.tsv",sep="\t");scores[name]=sc
    a=de[discovery].set_index("gene");b=de[external].set_index("gene")
    replication=a.loc[universe,["log2FC_BM_minus_primary","p_value","fdr_genome","is_prior_substrate"]].join(
        b[["log2FC_BM_minus_primary","p_value","fdr_genome"]],lsuffix="_discovery",rsuffix="_external")
    replication["same_direction"]=np.sign(replication.log2FC_BM_minus_primary_discovery)==np.sign(replication.log2FC_BM_minus_primary_external)
    replication.to_csv(tables/"cross_cohort_direction.tsv",sep="\t")
    pathway_file=root/cfg["pathways"]
    pathways=pathways_from_zip(pathway_file)
    for name,d in de.items():
        for direction,sign in (("up",1),("down",-1)):
            chosen=d.loc[(d.fdr_genome<.05)&(d.log2FC_BM_minus_primary*sign>.5),"gene"]
            ora(pathways,chosen,data[name].index).to_csv(tables/f"{name}_reactome_{direction}.tsv",sep="\t",index=False)
    # Substrate-only ORA has a different predeclared background from genome-wide DE.
    ora(pathways,signature,universe).to_csv(tables/"prior_substrate_reactome.tsv",sep="\t",index=False)
    x=ranks[discovery].loc[signature].T
    z=ranks[external].loc[signature].T
    sm=samples[discovery];y=(sm.group=="brain_metastasis").astype(int).to_numpy()
    oof,ext,model,folds,tuning=nested_paired_classifier(x,y,sm.patient_id.to_numpy(),z,seed)
    model["genes"]=signature;model["rank_universe_file"]="rank_universe.tsv";model["training_dataset"]=discovery
    model["rank_universe_sha256"]=sha256(models/"rank_universe.tsv")
    model["rank_universe_size"]=len(universe)
    write_json(models/"tissue_classifier.json",model);write_json(models/"inner_tuning.json",tuning)
    folds["sample_id"]=sm.index.to_numpy()[folds.row];folds.to_csv(models/"outer_folds.tsv",sep="\t",index=False)
    predictions={};metrics={}
    for name,p,label in ((discovery,oof,"nested_leave_patient_out"),(external,ext,"independent_HER2_validation")):
        sm=samples[name];yy=(sm.group=="brain_metastasis").astype(int).to_numpy()
        predictions[name]=pd.DataFrame({"sample_id":sm.index,"patient_id":sm.patient_id,"label":yy,"prediction":p,"evaluation":label})
        predictions[name].to_csv(tables/f"{name}_classifier_predictions.tsv",sep="\t",index=False)
        metrics[name]=binary_metrics(yy,p,sm.patient_id.to_numpy(),seed)
        metrics[name]["evaluation"]=label
    consensus_subtypes(x,samples[discovery],tables,figures,seed)
    figures_for_bulk(de,scores,samples,predictions,metrics,figures)
    module_tests=[]
    for cohort in cfg["cohorts"]:
        name=cohort["id"];sc=scores[name];sm=samples[name]
        for col in ("substrate_rank_score","KAT_rank_score","KDAC_rank_score"):
            if cohort["paired"]:
                neg,pos=pair_columns(sm);d=sc.loc[pos,col].to_numpy()-sc.loc[neg,col].to_numpy()
                p=stats.ttest_1samp(d,0).pvalue;delta=d.mean();test="paired_t"
            else:
                pos=sc.loc[sc.group=="brain_metastasis",col];neg=sc.loc[sc.group=="primary",col]
                p=stats.ttest_ind(pos,neg,equal_var=False).pvalue;delta=pos.mean()-neg.mean();test="Welch_t"
            module_tests.append({"cohort":name,"module":col,"mean_difference":float(delta),"p_value":float(p),"test":test})
    module_tests=pd.DataFrame(module_tests);module_tests["fdr_six_tests"]=bh(module_tests.p_value)
    module_tests.to_csv(tables/"module_tests.tsv",sep="\t",index=False)
    summary={"seed":seed,"method":"BCBM adaptation; tissue classification and paired transcriptomic contrast",
        "cohorts":audit,"shared_rank_universe":len(universe),"signature_genes_available":len(signature),"prior_signature_size":len(original_substrate),
        "active_prior_size":len(substrate),"excluded_ambiguous_symbols":PRIOR_EXCLUSIONS,
        "classifier":metrics,"pathway_annotation_sha256":sha256(pathway_file),"environment":environment(),
        "config_sha256":sha256(cp),"source_sha256":{str(p.relative_to(root)):sha256(p) for p in sorted(Path(__file__).parent.glob("*.py"))},
        "completed_utc":datetime.now(timezone.utc).isoformat(),
        "limitations":["No direct acetylation measurement; 110-substrate module is not original 15-gene AIScore",
        "Small paired discovery; independent validation limited to HER2-positive samples",
        "Organ microenvironment, time and treatment can confound tissue comparisons",
        "Conventional paired/Welch t tests; not limma empirical Bayes",
        "Cross-platform within-sample ranks are a stated adaptation, not raw expression pooling",
        "Subtypes exploratory; no prognostic or outcome-based selection",
        "No future brain metastasis risk or immunotherapy efficacy claim"]}
    write_json(out/"summary.json",summary)
    write_json(out/"run_status.json",{"state":"complete","completed_utc":summary["completed_utc"],"modules":["annotation_QC","paired_DE","independent_DE","module_scores","reactome_ORA","consensus_subtypes","nested_tissue_classifier","external_validation"]})
    print(json.dumps({"results":str(out),"classifier":metrics,"signature_coverage":len(signature)},ensure_ascii=False,indent=2))
    return summary


def run(config_path):
    """Record a failed run explicitly rather than leaving a stale 'running'."""
    try:
        return _run(config_path)
    except Exception as exc:
        cp=Path(config_path).resolve()
        try:
            cfg=json.loads(cp.read_text(encoding="utf-8"))
            root=(cp.parent/cfg.get("root","..")).resolve()
            write_json(root/cfg["results"]/"run_status.json",{"state":"failed",
                "failed_utc":datetime.now(timezone.utc).isoformat(),
                "error_type":type(exc).__name__,"error":str(exc)})
        except Exception:
            pass
        raise


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("config")
    args=parser.parse_args();run(args.config)


if __name__=="__main__":main()
