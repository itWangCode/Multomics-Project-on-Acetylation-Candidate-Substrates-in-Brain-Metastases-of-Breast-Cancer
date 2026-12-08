"""GSE2034 distant-relapse survival background demonstration, not BCBM prognosis.

The only outcome is the clinically verified time/event for ANY distant relapse.
The 110-gene literature prior is fixed before modeling; ambiguous TAZ is excluded.
No brain flags, univariate outcome screening, or held-out model selection.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import gzip
import io
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from statsmodels.duration.survfunc import SurvfuncRight
from threadpoolctl import threadpool_limits

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/methodology/src"))
from acetylomics.io import read_series,read_annotation,gene_expression,write_json,sha256,environment
from acetylomics.stats import percentile_expression,cindex
from acetylomics.survival import ridge_cox_holdout,validate_endpoint
from acetylomics.plotting import apply_style,save_figure,SOFT_PALETTE


def validate_gzip(path):
    with gzip.open(path,"rb") as handle:
        while handle.read(1024*1024):
            pass


def endpoint_contract(path):
    definition=json.loads(path.read_text(encoding="utf-8"))
    # The official raw time header includes relapse OR last follow-up. Together
    # with the explicit 0=no distant relapse event definition this validates
    # standard right censoring, without inventing any organ-specific times.
    if not definition.get("censoring_definition") and "last follow-up" in definition.get("time_unit_evidence","").lower() and "last follow-up" in definition.get("event_definition","").lower():
        definition["censoring_definition"]="Original relapse=0: right censored at the recorded last-follow-up time; preserve the original table coding"
    required=("endpoint","time_origin","time_unit","event_definition","source",
              "time_origin_evidence","time_unit_evidence","event_definition_evidence","censoring_definition")
    if any(not definition.get(key) for key in required):
        raise ValueError("Endpoint definition requires explicit clinical source and time-origin/unit/event evidence")
    label=definition["endpoint"].lower()
    if "distant" not in label or "brain" in label or "overall" in label:
        raise ValueError("This runner requires ANY distant-relapse endpoint; brain-specific/OS labels are incompatible")
    if definition["time_unit"].lower() not in ("months","month"):
        raise ValueError("GSE2034 runner expects validated months without inferred unit conversion")
    if not any(word in definition["time_origin"].lower() for word in ("surgery","resection","operation")):
        raise ValueError("Surgical time origin must be independently verified")
    return definition


def verify_original_clinical(family,clinical):
    rows=[];inside=False
    with gzip.open(family,"rt",encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("!series_table_begin"):
                inside="Patient clinical parameters" in line
            elif inside and line.startswith("!series_table_end"):
                break
            elif inside:
                rows.append(line)
    if not rows:raise ValueError("Original named clinical table absent")
    raw=pd.read_csv(io.StringIO("".join(rows)),sep="\t",dtype=str).set_index("GEO asscession number")
    if raw.index.has_duplicates or set(raw.index)!=set(clinical.sample_id):raise ValueError("Original clinical/GSM identities mismatch")
    raw=raw.loc[clinical.sample_id]
    for supplied,original in (("time","time to relapse or last follow-up (months)"),("event","relapse (1=True)")):
        if not np.array_equal(clinical[supplied].to_numpy(),pd.to_numeric(raw[original],errors="raise").to_numpy()):
            raise ValueError(f"Standardized {supplied} differs from original clinical table")
    if list(clinical.patient_id.astype(str))!=list(raw.PID.astype(str)):
        raise ValueError("Standardized patient IDs differ from original clinical table")
    return {"raw_table_rows":len(raw),"raw_event_1":int(pd.to_numeric(raw["relapse (1=True)"]).sum()),
            "raw_event_0":int((pd.to_numeric(raw["relapse (1=True)"])==0).sum()),
            "all_patient_ids_times_events_match_original":True,
            "series_summary_discrepancy":"Series prose states 106/180; original named patient clinical table contains 107 events/179 censored. Preserve original row-level coding."}


def conditional_cindex_ci(test,seed,n=2000):
    rng=np.random.default_rng(seed);values=[]
    for _ in range(n):
        ix=rng.integers(0,len(test),len(test));sample=test.iloc[ix]
        c=cindex(sample.time.to_numpy(),sample.event.to_numpy(),sample.risk.to_numpy())
        if np.isfinite(c):values.append(c)
    if len(values)<.95*n:raise ValueError("Too many bootstrap samples lack comparable event pairs")
    return [float(v) for v in np.quantile(values,[.025,.975])],len(values)


def km_plot(predictions,out):
    apply_style()
    fig,axes=plt.subplots(1,2,figsize=(12,4.5),sharey=True)
    for ax,split in zip(axes,("train","heldout")):
        for group,color in zip(("low","high"),SOFT_PALETTE[:2]):
            d=predictions[(predictions.split==split)&(predictions.risk_group==group)]
            if not len(d):continue
            sf=SurvfuncRight(d.time,d.event)
            final_prob=float(sf.surv_prob[-1]) if len(sf.surv_prob) else 1.
            ax.step(np.r_[0,sf.surv_times,d.time.max()],np.r_[1,sf.surv_prob,final_prob],where="post",color=color,
                    label=f"{group}: n={len(d)}, events={int(d.event.sum())}")
            censor=d.loc[d.event.eq(0),"time"].to_numpy()
            ix=np.searchsorted(sf.surv_times,censor,side="right")-1
            ys=np.where(ix>=0,sf.surv_prob[np.maximum(ix,0)],1.) if len(sf.surv_prob) else np.ones(len(censor))
            ax.plot(censor,ys,"+",color=color,ms=4,alpha=.8)
        ax.set(title=f"GSE2034 {split}",xlabel="Months from primary surgery",ylim=(0,1.02))
        ax.legend(fontsize=8,loc="lower left")
    axes[0].set_ylabel("Distant-relapse-free survival")
    fig.suptitle("Breast-cancer background demonstration; training-median cutoff frozen",fontsize=11)
    fig.tight_layout();save_figure(fig,out/"distant_relapse_KM.png");plt.close(fig)


def run(root=ROOT,seed=20261115):
    root=Path(root).resolve();data=root/"data/bulk/bcbm";raw=data/"raw/GSE2034"
    out=root/"results/background/GSE2034";out.mkdir(parents=True,exist_ok=True)
    status=out/"run_status.json"
    write_json(status,{"state":"running","started_utc":datetime.now(timezone.utc).isoformat()})
    try:
        matrix=raw/"GSE2034_series_matrix.txt.gz";family=raw/"GSE2034_family.soft.gz"
        clinical_path=data/"metadata/GSE2034_clinical.tsv"
        contract_path=data/"metadata/GSE2034_endpoint.json"
        annotation=data/"raw/platforms/GPL96.annot.gz"
        prior_path=root/"data/references/derived/substrates_110.csv"
        for path in (matrix,family,annotation,clinical_path,contract_path,prior_path):
            if not path.exists():raise FileNotFoundError(f"Required verified input missing: {path}")
        for path in (matrix,family,annotation):validate_gzip(path)
        definition=endpoint_contract(contract_path)
        clinical=pd.read_csv(clinical_path,sep="\t",dtype={"sample_id":str,"patient_id":str})
        for field in ("sample_id","patient_id","time","event"):
            if field not in clinical:raise ValueError(f"Clinical field missing: {field}")
        if clinical.sample_id.isna().any() or clinical.sample_id.duplicated().any():raise ValueError("Invalid clinical sample identifiers")
        # No substitution of site-specific flags is permitted. Field mapping is
        # supplied in the independently verified clinical endpoint contract.
        if definition.get("event_column","event")!="event" or definition.get("time_column","time")!="time":
            raise ValueError("Standardized time/event fields must be linked to raw columns in the endpoint contract")
        clinical["time"]=pd.to_numeric(clinical.time,errors="raise")
        clinical["event"]=pd.to_numeric(clinical.event,errors="raise")
        validate_endpoint(clinical,definition)
        clinical_audit=verify_original_clinical(family,clinical)
        write_json(out/"clinical_source_audit.json",clinical_audit)
        probes,meta=read_series(matrix)
        if set(clinical.sample_id)!=set(probes.columns):raise ValueError("Clinical and expression sample sets differ; no silent outcome-based exclusion")
        clinical=clinical.set_index("sample_id",drop=False).loc[probes.columns].reset_index(drop=True)
        expr=gene_expression(probes,read_annotation(annotation),"linear_positive")
        # Rank is within a sample over all unambiguously measured GPL96 genes.
        # Such within-sample ranks are invariant to a positive monotone log map.
        universe=sorted(expr.index)
        prior=sorted(set(pd.read_csv(prior_path).iloc[:,0].dropna().astype(str)))
        excluded={"TAZ":"Ambiguous historical symbol: WWTR1 coactivator versus TAFAZZIN; no stable identifier to resolve"}
        genes=sorted((set(prior)-set(excluded))&set(universe))
        if len(genes)<.8*(len(prior)-len(excluded)):raise ValueError("Insufficient measured predeclared substrate coverage")
        coverage=pd.DataFrame({"gene":prior,"included":[g in genes for g in prior],
                               "exclusion_reason":[excluded.get(g,"not measured by unambiguous GPL96 mapping" if g not in genes else "") for g in prior]})
        coverage.to_csv(out/"substrate_coverage.tsv",sep="\t",index=False)
        pd.DataFrame({"gene":universe}).to_csv(out/"rank_universe.tsv",sep="\t",index=False)
        ranks=percentile_expression(expr,universe)
        features=ranks.loc[genes].T.copy();features.index=clinical.patient_id
        features.to_csv(out/"prespecified_substrate_rank_features.tsv.gz",sep="\t",compression="gzip")
        print(f"Validated {len(clinical)} patients, {int(clinical.event.sum())} distant events, {len(genes)} fixed genes",flush=True)
        # These are small dense Cox optimization problems. Avoid 24-thread
        # BLAS scheduling overhead; this changes no splits, model or objective.
        with threadpool_limits(limits=1):
            predictions,model=ridge_cox_holdout(features,clinical,definition,seed=seed)
        heldout=predictions[predictions.split.eq("heldout")]
        interval,successful=conditional_cindex_ci(heldout,seed)
        model.update({"genes":genes,"rank_universe_sha256":sha256(out/"rank_universe.tsv"),
                      "transformation":"within-sample percentile ranks across all unambiguously GPL96-measured genes", "excluded_ambiguous_symbols":excluded})
        write_json(out/"ridge_cox_model.json",model)
        predictions.to_csv(out/"patient_predictions.tsv",sep="\t",index=False)
        pd.DataFrame({"gene":genes,"coefficient":model["coefficients"],"training_mean":model["means"],"training_scale":model["scales"]}).to_csv(out/"model_coefficients.tsv",sep="\t",index=False)
        km_plot(predictions,out)
        inputs=(matrix,family,annotation,clinical_path,contract_path,prior_path)
        summary={"dataset":"GSE2034","role":"single-cohort breast-cancer distant-relapse survival methodology demonstration",
            "endpoint_definition":definition,"patients":len(clinical),"distant_relapse_events":int(clinical.event.sum()),
            "clinical_source_audit":clinical_audit,
            "features":len(genes),"prior_genes":len(prior),"rank_background":len(universe),
            "split":"70/30 fixed stratified patient holdout; seed 20261115","seed":seed,
            "train_n":model["train_n"],"test_n":model["test_n"],"train_events":model["train_events"],"test_events":model["test_events"],
            "alpha":model["alpha"],"heldout_Cindex":model["heldout_Cindex"],"heldout_Cindex_ci95_conditional_bootstrap":interval,
            "bootstrap_n":2000,"bootstrap_successful":successful,
            "bootstrap_note":"Patient bootstrap of fixed test predictions conditional on this split/model; does not include model-refit or split uncertainty",
            "exclusions":excluded,"environment":environment(),
            "input_sha256":{str(p.relative_to(root)):sha256(p) for p in inputs},
            "source_sha256":{str(p.relative_to(root)):sha256(p) for p in [Path(__file__),root/"code/methodology/src/acetylomics/survival.py",root/"code/methodology/src/acetylomics/stats.py",root/"code/methodology/src/acetylomics/io.py",root/"code/methodology/src/acetylomics/plotting.py"]},
            "limitations":["Not a BCBM postoperative survival model; endpoint is ANY distant relapse","Single-cohort held-out test, not external validation",
                "No feature selection from outcomes; all available prior substrates excluding ambiguous TAZ retained","No direct acetylation-level measurement",
                "No clinical covariate adjustment; ER/subtype and proliferation can confound interpretation","No absolute clinical-risk calibration or clinical decision recommendation"]}
        write_json(out/"summary.json",summary)
        write_json(status,{"state":"complete","completed_utc":datetime.now(timezone.utc).isoformat()})
        print(json.dumps(summary,indent=2),flush=True)
        return summary
    except Exception as exc:
        write_json(status,{"state":"failed","error_type":type(exc).__name__,"error":str(exc),"failed_utc":datetime.now(timezone.utc).isoformat()})
        raise


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--root",type=Path,default=ROOT)
    args=parser.parse_args();run(args.root)
