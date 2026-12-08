"""Secondary transfer only: primary tumors selected for known relapse (GSE12276).

No model fitting or threshold selection. Brain+other is retained as brain-involved.
This evaluates an explicit endpoint shift; it is not a population risk model.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score,average_precision_score
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"code/methodology/src"))
from acetylomics.io import read_series,read_annotation,gene_expression,write_json,sha256
from acetylomics.predict import predict
from acetylomics.models import binary_metrics


def main():
    data=ROOT/"data/bulk/bcbm";out=ROOT/"results/bcbm/relapse_transfer";out.mkdir(parents=True,exist_ok=True)
    matrix=data/"raw/GSE12276/GSE12276_series_matrix.txt.gz";annotation=data/"raw/platforms/GPL570.annot.gz"
    probes,_=read_series(matrix)
    expr=gene_expression(probes,read_annotation(annotation),"linear_positive")
    expr.to_csv(data/"processed/bulk/GSE12276_gene_log2.tsv.gz",sep="\t",compression="gzip")
    models=ROOT/"results/bcbm/bulk/models"
    predictions=predict(expr,models/"tissue_classifier.json",models/"rank_universe.tsv")
    samples=pd.read_csv(data/"metadata/GSE12276_samples.tsv",sep="\t").set_index("sample_id")
    predictions=predictions.set_index("sample_id").join(samples)
    predictions["brain_involved"]=(predictions.relapse_site_raw.isin(["brain","brain+other"])).astype(int)
    y=predictions.brain_involved.to_numpy();p=predictions.brain_tissue_classifier_probability.to_numpy()
    summary=binary_metrics(y,p,predictions.patient_id.to_numpy(),20261115)
    summary["average_precision"]=float(average_precision_score(y,p));summary["brain_involved_prevalence"]=float(y.mean())
    summary.update({"dataset":"GSE12276","positive_definition":"raw relapse site brain or brain+other",
        "negative_definition":"raw relapse site other or local; no unrelapsed controls",
        "role":"secondary frozen tissue-score transfer to different endpoint; no fitting on this dataset",
        "raw_groups":predictions.relapse_site_raw.value_counts().to_dict(),
        "limitations":["All patients selected for relapse; not representative absolute brain-risk estimation",
        "Tissue classifier trained on existing metastases has a different target from primary relapse site",
        "No survival inference: time field lacks a validated event/censoring contract",
        "Local relapses included as negative only in this prespecified exploratory contrast"],
        "input_sha256":{"matrix":sha256(matrix),"annotation":sha256(annotation)}})
    predictions.to_csv(out/"frozen_score_predictions.tsv",sep="\t")
    write_json(out/"summary.json",summary);print(summary)


if __name__=="__main__":main()
