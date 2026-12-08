"""Patient-level ridge Cox with explicit, validated endpoint metadata.

This module never invents censoring status or substitutes brain-relapse flags
for the event corresponding to a generic relapse time.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
import warnings
from statsmodels.tools.sm_exceptions import ConvergenceWarning
from statsmodels.duration.hazard_regression import PHReg
from sklearn.model_selection import StratifiedKFold, train_test_split
from sklearn.preprocessing import StandardScaler
from scipy.optimize import minimize
from .stats import cindex


def validate_endpoint(clinical, definition):
    for key in ("endpoint", "time_origin", "time_unit", "event_definition", "source"):
        if not definition.get(key):raise ValueError(f"Explicit endpoint metadata missing: {key}")
    required={"patient_id","time","event"}
    if not required.issubset(clinical.columns):raise ValueError(f"Missing fields: {required-set(clinical.columns)}")
    if clinical.patient_id.duplicated().any():raise ValueError("One row per independent patient required")
    if clinical.patient_id.isna().any() or clinical.patient_id.astype(str).str.strip().eq("").any():raise ValueError("Missing patient identifiers")
    t=pd.to_numeric(clinical.time,errors="raise").to_numpy()
    e=pd.to_numeric(clinical.event,errors="raise").to_numpy()
    if not np.isfinite(t).all() or not (t>0).all():raise ValueError("Invalid follow-up times")
    if not set(np.unique(e)).issubset({0,1}):raise ValueError("Event must be validated 0/1")
    if e.sum()<15:raise ValueError("Too few events for this demonstrator")
    return t,e.astype(int)


def fit_ridge(x,t,e,alpha):
    scaler=StandardScaler().fit(x)
    z=scaler.transform(x)
    if not np.isfinite(alpha) or alpha<=0:raise ValueError("Positive finite ridge alpha required")
    model=PHReg(t,z,status=e,ties="efron")
    # The documented smooth L2 objective is -loglike(beta)/nobs + alpha*||b||²/2.
    # Preserve Efron ties on this full PHReg. In the installed statsmodels,
    # fit_regularized reconstructs coordinate submodels WITHOUT forwarding ties
    # and thus silently uses Breslow when event times tie. This full-objective
    # optimizer fixes that distinction; it is not numerically equivalent to the
    # old coordinate implementation on tied-time data (see regression tests).
    def objective(beta):
        value=-model.loglike(beta)/model.nobs + .5*alpha*np.dot(beta,beta)
        gradient=-model.score(beta)/model.nobs + alpha*beta
        return float(value),gradient
    fit=minimize(objective,np.zeros(z.shape[1]),jac=True,method="L-BFGS-B",
                 options={"ftol":1e-13,"gtol":1e-8,"maxiter":2000,"maxls":50})
    coefficients=np.asarray(fit.x)
    gradient_inf=float(np.max(np.abs(objective(coefficients)[1])))
    if not fit.success or not np.isfinite(gradient_inf) or gradient_inf>1e-5:
        raise ValueError(f"Ridge Cox optimization did not converge: {fit.message}; gradient infinity norm={gradient_inf}")
    if not np.isfinite(coefficients).all():raise ValueError("Cox optimization returned invalid coefficients")
    scaler.cox_optimizer_diagnostics_={"method":"L-BFGS-B analytic PHReg score","converged":True,
        "objective":"-Efron_partial_loglike/nobs + alpha*sum(beta^2)/2",
        "objective_value":float(fit.fun),"gradient_infinity_norm":gradient_inf,"iterations":int(fit.nit)}
    return scaler,coefficients


def ridge_cox_holdout(features, clinical, definition, seed=20261115):
    """Fixed 70/30 patient split, training-only 4-fold alpha selection.

    This demonstrates survival methodology in one cohort. It is explicitly not
    independent-cohort validation. Features must be prespecified without labels.
    """
    t,e=validate_endpoint(clinical,definition)
    if isinstance(features,pd.DataFrame) and list(features.index.astype(str)) != list(clinical.patient_id.astype(str)):
        raise ValueError("Feature rows must be explicitly indexed and ordered by clinical patient_id")
    x=np.asarray(features,dtype=float)
    if x.ndim!=2 or x.shape[1]<1 or len(x)!=len(t) or not np.isfinite(x).all():raise ValueError("Invalid feature matrix")
    ix=np.arange(len(t));train,test=train_test_split(ix,test_size=.3,stratify=e,random_state=seed)
    folds=list(StratifiedKFold(4,shuffle=True,random_state=seed).split(train,e[train]))
    candidates=[.01,.1,1.,10.];tuning=[]
    for alpha in candidates:
        fold_c=[]
        for a,b in folds:
            tr,va=train[a],train[b]
            scaler,beta=fit_ridge(x[tr],t[tr],e[tr],alpha)
            risk=scaler.transform(x[va])@beta
            fold_c.append(cindex(t[va],e[va],risk))
        if not np.isfinite(fold_c).all():raise ValueError("No comparable event pairs in a validation fold; revise sample size or design")
        tuning.append(float(np.mean(fold_c)))
    alpha=candidates[int(np.argmax(tuning))]
    scaler,beta=fit_ridge(x[train],t[train],e[train],alpha)
    risk=scaler.transform(x)@beta
    cutoff=float(np.median(risk[train]))
    predictions=clinical.copy();predictions["risk"]=risk
    predictions["split"]=np.where(np.isin(ix,train),"train","heldout")
    predictions["risk_group"]=np.where(risk>cutoff,"high","low")
    model={"type":"ridge_Cox_Efron","alpha":alpha,"training_only_cv_Cindex":dict(zip(map(str,candidates),tuning)),
        "optimizer":scaler.cox_optimizer_diagnostics_,
        "coefficients":beta.tolist(),"means":scaler.mean_.tolist(),"scales":scaler.scale_.tolist(),
        "training_cutoff":cutoff,"risk_direction":"larger means greater hazard; never refit on test",
        "endpoint_definition":definition,"seed":seed,
        "train_n":len(train),"test_n":len(test),"train_events":int(e[train].sum()),"test_events":int(e[test].sum()),
        "heldout_Cindex":float(cindex(t[test],e[test],risk[test])),
        "limitation":"single-cohort holdout demonstration; not independent BCBM prognosis validation"}
    return predictions,model
