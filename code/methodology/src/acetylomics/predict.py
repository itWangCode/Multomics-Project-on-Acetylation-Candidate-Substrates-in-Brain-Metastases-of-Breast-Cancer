"""Apply a frozen tissue classifier without accepting outcome labels."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from .stats import percentile_expression
from .io import sha256


def predict(expression, model_path, universe_path):
    model=json.loads(Path(model_path).read_text(encoding="utf-8"))
    if not model.get("rank_universe_sha256"):
        raise ValueError("Classifier lacks a locked rank-universe checksum; regenerate it with the audited pipeline")
    if sha256(universe_path) != model["rank_universe_sha256"]:
        raise ValueError("Rank-universe file differs from the file locked during training")
    universe=pd.read_csv(universe_path,sep="\t").gene.tolist()
    missing=set(universe)-set(expression.index)
    if missing:
        raise ValueError(f"{len(missing)} locked rank-universe genes absent; platform incompatible. Do not silently zero-impute.")
    ranks=percentile_expression(expression,universe)
    z=ranks.loc[model["genes"]].T.to_numpy()
    means, scales, coefficients = (np.asarray(model[name], dtype=float) for name in ("means", "scales", "coefficients"))
    if any(a.shape != (z.shape[1],) for a in (means, scales, coefficients)) or not all(np.isfinite(a).all() for a in (means, scales, coefficients)) or (scales <= 0).any():
        raise ValueError("Invalid frozen-model dimensions, coefficients or scaling parameters")
    if len(set(model["genes"])) != len(model["genes"]) or not np.isfinite(model["intercept"]):
        raise ValueError("Invalid frozen-model feature identifiers or intercept")
    linear=((z-np.asarray(model["means"]))/np.asarray(model["scales"]))@np.asarray(model["coefficients"])+model["intercept"]
    p=1/(1+np.exp(-np.clip(linear,-700,700)))
    return pd.DataFrame({"sample_id":expression.columns,"brain_tissue_classifier_probability":p,
                         "predicted_group":np.where(p>=model["threshold"],"brain_metastasis","primary")})
