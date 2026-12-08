"""Exploratory ASI ranking, separate enzyme families, without label-derived AS.

Balanced class weights replace SMOTE to avoid synthetic sibling leakage into
inner tuning folds. Five label-independent annotation features are retained.
No calibrated biological interaction-probability claim is made.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import pandas as pd
from sklearn.impute import SimpleImputer
from sklearn.metrics import roc_auc_score, average_precision_score, precision_recall_fscore_support, confusion_matrix
from sklearn.model_selection import GridSearchCV, StratifiedKFold, train_test_split
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

KAT = ['KAT2A','KAT2B','CREBBP','EP300','KAT5','KAT6A','KAT6B','KAT7','KAT8','CLOCK','KAT14','ESCO1','ESCO2','HAT1','ATAT1']
KDAC = ['HDAC'+str(i) for i in range(1,12)] + ['SIRT'+str(i) for i in range(1,8)]
FEATURES = ['NMI','BP','CC','MF','PPI.NS']

def fit_model(train):
    folds=min(5,int(train.label.value_counts().min()))
    if folds<2: raise ValueError('Insufficient labels for independent inner tuning')
    pipeline=Pipeline([('impute',SimpleImputer(strategy='median')),('scale',StandardScaler()),
                       ('svm',SVC(kernel='rbf',class_weight='balanced',probability=True,random_state=20261115))])
    grid=GridSearchCV(pipeline,{'svm__C':[.1,1,10,100],'svm__gamma':[.01,.1,1]},
                      scoring='average_precision',cv=StratifiedKFold(folds,shuffle=True,random_state=20261115),n_jobs=1)
    grid.fit(train[FEATURES],train.label)
    return grid

def evaluate(train,test,family,split,out):
    if train.label.nunique()!=2 or test.label.nunique()!=2: raise ValueError(f'{family}/{split}: both labels required')
    fit=fit_model(train)
    prob=fit.predict_proba(test[FEATURES])[:,list(fit.classes_).index(1)]
    pred=(prob>=.5).astype(int)
    precision,recall,f1,_=precision_recall_fscore_support(test.label,pred,average='binary',zero_division=0)
    tn,fp,fn,tp=confusion_matrix(test.label,pred,labels=[0,1]).ravel()
    metrics={'family':family,'split':split,'n_train':len(train),'n_test':len(test),
             'ROC_AUC':roc_auc_score(test.label,prob),'PR_AUC_average_precision':average_precision_score(test.label,prob),
             'sensitivity':recall,'specificity':tn/(tn+fp),'precision':precision,'F1':f1,
             'test_positive_fraction':float(test.label.mean()),'params':json.dumps(fit.best_params_)}
    rows=test[['enzyme','substrate','label']].copy();rows['score']=prob
    rows.to_csv(out/f'heldout_predictions_{family}_{split}.csv',index=False)
    return metrics

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1]);parser.add_argument('--features-dir',type=Path)
    args=parser.parse_args();base=args.features_dir or args.root/'results'/'legacy'/'05_fig2'
    fp=pd.read_csv(base/'features_pairs.csv');cf=pd.read_csv(base/'candidate_features_raw.csv')
    if fp.duplicated(['enzyme','substrate']).any(): raise ValueError('Duplicate enzyme/substrate pairs; regenerate a unique labeled table')
    if not set(fp.label.unique()).issubset({0,1}): raise ValueError('Labels must be explicit 0/1')
    metrics=[];rankings=[];family_substrates={}
    for family,enzymes in [('AT',KAT),('KDAC',KDAC)]:
        d=fp[fp.enzyme.isin(enzymes)].copy()
        train,test=train_test_split(d,test_size=.15,random_state=20261115,stratify=d.label)
        metrics.append(evaluate(train,test,family,'random_85_15',base))
        counts=d.groupby('enzyme').size().sort_values(ascending=False)
        held=counts.index[:2].tolist()
        test=d[d.enzyme.isin(held)];train=d[~d.enzyme.isin(held)]
        row=evaluate(train,test,family,'two_enzyme_exclusion',base);row['held_enzymes']=';'.join(held);metrics.append(row)
        final=fit_model(d);candidates=cf[cf.enzyme.isin(enzymes)].copy()
        candidates['score']=final.predict_proba(candidates[FEATURES])[:,list(final.classes_).index(1)]
        candidates['pred']=candidates.score.gt(.9).astype(int);candidates['family']=family;rankings.append(candidates)
        family_substrates[family]=set(d.loc[d.label.eq(1),'substrate'])|set(candidates.loc[candidates.pred.eq(1),'substrate'])
    pd.DataFrame(metrics).to_csv(base/'roc_metrics_audited.csv',index=False)
    pd.concat(rankings).to_csv(base/'predicted_pairs_audited.csv',index=False)
    pd.DataFrame({'substrate':sorted(family_substrates['AT']&family_substrates['KDAC'])}).to_csv(base/'candidate_substrates_audited.csv',index=False)
    (base/'ASI_validation_notes.json').write_text(json.dumps({'features':FEATURES,'excluded_feature':'AS: label-derived background leakage',
        'oversampling':'none; class_weight=balanced','tuning':'imputation/scaling and SVM inside training-only inner CV',
        'threshold':'.9: computational ranking cutoff, not calibrated biochemical probability',
        'limitations':['random negative pairs may contain undiscovered positives','internal annotation-based validation is not biochemical validation','five-feature model deviates from paper six-feature model']},indent=2),encoding='utf-8')
    print(pd.DataFrame(metrics).to_string(index=False))

if __name__=='__main__': main()
