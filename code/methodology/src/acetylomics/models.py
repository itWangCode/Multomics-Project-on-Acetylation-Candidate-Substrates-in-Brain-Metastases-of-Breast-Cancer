"""Small-sample models: tune only inside training patients, freeze before validation."""
from __future__ import annotations
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold, LeaveOneGroupOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, balanced_accuracy_score, brier_score_loss


def classifier(c, seed):
    return make_pipeline(StandardScaler(), LogisticRegression(C=c, penalty="l2", solver="liblinear", max_iter=5000, random_state=seed))


def select_c(x, y, groups, seed, grid=(.01, .1, 1., 10.)):
    if len(np.unique(groups)) < 2:
        raise ValueError("At least two independent training patients needed for inner CV")
    splits = list(GroupKFold(n_splits=min(4, len(np.unique(groups)))).split(x, y, groups))
    scores = []
    for c in grid:
        pred = np.full(len(y), np.nan)
        for train, test in splits:
            assert not set(groups[train]) & set(groups[test])
            if len(np.unique(y[train])) != 2 or len(np.unique(y[test])) != 2:
                raise ValueError("Grouped folds must contain both classes; revise design")
            m = classifier(c, seed).fit(x[train], y[train])
            pred[test] = m.predict_proba(x[test])[:, 1]
        scores.append(roc_auc_score(y, pred))
    # Deterministic: strongest regularization wins ties.
    best = int(np.argmax(scores))
    return grid[best], dict(zip(map(str, grid), scores))


def auc_bootstrap(y, p, groups, seed=20261115, n=2000):
    y, p, groups = np.asarray(y), np.asarray(p, dtype=float), np.asarray(groups)
    if y.ndim != 1 or p.ndim != 1 or groups.ndim != 1 or not len(y) == len(p) == len(groups):
        raise ValueError("Bootstrap labels, predictions and patients must be aligned")
    if not set(np.unique(y)).issubset({0, 1}) or len(np.unique(y)) != 2 or not np.isfinite(p).all():
        raise ValueError("AUC requires two explicit binary classes and finite predictions")
    if pd.isna(groups).any() or any(not str(g).strip() for g in groups):
        raise ValueError("Missing patient identifiers")
    rng = np.random.default_rng(seed)
    units = np.unique(groups)
    by = {g: np.flatnonzero(groups == g) for g in units}
    values = []
    for _ in range(n):
        ix = np.concatenate([by[g] for g in rng.choice(units, len(units), replace=True)])
        if len(np.unique(y[ix])) == 2:
            values.append(roc_auc_score(y[ix], p[ix]))
    if not values:
        raise ValueError("No bootstrap sample contains both classes")
    return [float(v) for v in np.quantile(values, [.025, .975])]


def binary_metrics(y, pred, groups, seed):
    y, pred, groups = np.asarray(y), np.asarray(pred, dtype=float), np.asarray(groups)
    return {"auc": float(roc_auc_score(y, pred)), "auc_ci95_cluster_bootstrap": auc_bootstrap(y, pred, groups, seed),
        "balanced_accuracy_at_0.5": float(balanced_accuracy_score(y, pred >= .5)),
        "brier": float(brier_score_loss(y, pred)), "n": int(len(y)), "positive": int(y.sum()),
        "ci_note": "Conditional bootstrap of saved predictions; internal CV training dependence not fully captured"}


def nested_paired_classifier(train, y, patients, external, seed):
    x, y, patients, external = np.asarray(train, dtype=float), np.asarray(y), np.asarray(patients), np.asarray(external, dtype=float)
    if x.ndim != 2 or external.ndim != 2 or x.shape[1] != external.shape[1] or not len(x) == len(y) == len(patients):
        raise ValueError("Training features, labels, patient IDs and external features do not align")
    if not np.isfinite(x).all() or not np.isfinite(external).all() or not set(np.unique(y)).issubset({0, 1}):
        raise ValueError("Finite features and explicit 0/1 labels required")
    if pd.isna(patients).any() or any(not str(g).strip() for g in patients) or len(np.unique(patients)) < 3:
        raise ValueError("At least three identified independent patient pairs required")
    for patient in np.unique(patients):
        labels = y[patients == patient]
        if len(labels) != 2 or set(labels) != {0, 1}:
            raise ValueError("Paired classifier requires exactly one primary and one BM sample per patient")
    y = y.astype(int)
    predictions = np.full(len(y), np.nan)
    records, tuning = [], []
    for fold, (tr, te) in enumerate(LeaveOneGroupOut().split(x, y, patients)):
        if set(patients[tr]) & set(patients[te]):
            raise AssertionError("Patient leakage")
        c, scores = select_c(x[tr], y[tr], patients[tr], seed)
        m = classifier(c, seed).fit(x[tr], y[tr])
        predictions[te] = m.predict_proba(x[te])[:, 1]
        for index in te:
            records.append({"row": int(index), "fold": fold, "test_patient": str(patients[index]), "chosen_C": c,
                            "training_patients": ";".join(sorted(map(str, set(patients[tr]))))})
        tuning.append({"fold": fold, "inner_auc": scores})
    c, scores = select_c(x, y, patients, seed)
    frozen = classifier(c, seed).fit(x, y)
    # No validation labels are accepted by this function.
    external_predictions = frozen.predict_proba(np.asarray(external))[:, 1]
    scaler, regression = frozen.steps[0][1], frozen.steps[1][1]
    model = {"type": "StandardScaler_then_L2_logistic", "C": c, "inner_auc_full_training": scores,
        "means": scaler.mean_.tolist(), "scales": scaler.scale_.tolist(),
        "coefficients": regression.coef_[0].tolist(), "intercept": float(regression.intercept_[0]),
        "positive_class": "brain_metastasis", "threshold": .5, "seed": seed,
        "purpose": "existing tissue classification; not prospective brain metastasis risk or clinical decision"}
    return predictions, external_predictions, model, pd.DataFrame(records), tuning
