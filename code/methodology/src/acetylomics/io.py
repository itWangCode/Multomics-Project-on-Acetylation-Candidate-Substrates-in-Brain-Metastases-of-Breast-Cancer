"""GEO inputs are immutable; every transformation is recorded separately."""
from __future__ import annotations
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import sys
import platform
import importlib.metadata
import numpy as np
import pandas as pd


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def read_series(path):
    """Read a series matrix with accession alignment; preserve repeated metadata."""
    opener = gzip.open if str(path).endswith(".gz") else open
    meta, rows, in_table = {}, [], False
    with opener(path, "rt", encoding="utf-8", errors="strict") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                rows.append(line)
            elif line.startswith("!Sample_"):
                vals = next(csv.reader([line.rstrip("\r\n")], delimiter="\t"))
                key = vals[0][1:]
                if key in meta:
                    n = 2
                    while f"{key}_{n}" in meta:
                        n += 1
                    key = f"{key}_{n}"
                meta[key] = vals[1:]
    if not rows:
        raise ValueError(f"No series expression table: {path}")
    matrix = pd.read_csv(io.StringIO("".join(rows)), sep="\t", index_col=0)
    matrix.index = matrix.index.astype(str)
    matrix.columns = matrix.columns.astype(str)
    if matrix.index.has_duplicates or matrix.columns.has_duplicates:
        raise ValueError("Duplicate probe or sample identifiers")
    matrix = matrix.apply(pd.to_numeric, errors="raise")
    if not np.isfinite(matrix.to_numpy()).all():
        raise ValueError("Missing/nonfinite expression values require explicit handling")
    samples = pd.DataFrame(meta)
    if "Sample_geo_accession" not in samples:
        raise ValueError("GEO sample accession missing")
    samples.index = samples["Sample_geo_accession"]
    if samples.index.has_duplicates:
        raise ValueError("Duplicate GEO metadata sample accessions")
    if set(matrix.columns) != set(samples.index):
        raise ValueError("Matrix and metadata sample sets differ")
    return matrix, samples.loc[matrix.columns]


def read_annotation(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    lines, started = [], False
    with opener(path, "rt", encoding="utf-8", errors="strict") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                started = True
            elif line.startswith("!platform_table_end"):
                break
            elif started or (not line.startswith(("#", "!", "^")) and line.strip()):
                lines.append(line)
    a = pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str, keep_default_na=False)
    symbol_col = next((c for c in a.columns if c.lower().replace("_", " ") == "gene symbol"), None)
    if symbol_col is None:
        raise ValueError(f"No Gene symbol column in {path}: {list(a.columns)}")
    probes = a.iloc[:, 0].astype(str)
    symbols = a[symbol_col].str.strip()
    # Ambiguous mappings are discarded rather than assigning expression to many genes.
    valid = symbols.str.match(r"^[A-Za-z][A-Za-z0-9.-]*$") & ~symbols.isin(["NA", "NULL"])
    result = pd.Series(symbols[valid].values, index=probes[valid], name="gene")
    if result.index.has_duplicates:
        raise ValueError("Duplicate annotated probe IDs require explicit resolution")
    return result


def gene_expression(probes, annotation, scale):
    if scale not in ("log2", "linear_positive"):
        raise ValueError("Declare scale explicitly from the GEO processing record")
    x = probes.copy()
    if scale == "linear_positive":
        if (x.to_numpy() <= 0).any():
            raise ValueError("Nonpositive linear intensity; do not silently add an arbitrary offset")
        x = np.log2(x)
    mapping = annotation.reindex(x.index)
    keep = mapping.notna()
    x = x.loc[keep].groupby(mapping[keep], sort=True).median()
    if len(x) < 1000:
        raise ValueError("Unexpectedly few annotated genes; verify platform")
    return x


def pair_columns(samples, negative="primary", positive="brain_metastasis"):
    """Never infer pairs from matrix column order."""
    if samples.index.has_duplicates or samples["sample_id"].duplicated().any():
        raise ValueError("Duplicate samples")
    for field in ("patient_id", "pair_id"):
        if field not in samples or samples[field].isna().any() or samples[field].astype(str).str.strip().eq("").any():
            raise ValueError(f"Missing {field}")
    if not samples.group.isin([negative, positive]).all():
        raise ValueError("Unexpected group label; paired comparison requires explicit binary labels")
    subset = samples[samples.group.isin([negative, positive])]
    if subset.pair_id.isna().any() or (subset.pair_id.astype(str).str.strip() == "").any():
        raise ValueError("Missing pair identifier")
    first, second = [], []
    if subset.groupby("patient_id").pair_id.nunique().gt(1).any():
        raise ValueError("Multiple pairs per patient are not independent paired observations")
    for pid, g in subset.groupby("pair_id", sort=True):
        if len(g) != 2 or set(g.group) != {negative, positive}:
            raise ValueError(f"Incomplete or repeated pair {pid}")
        if g.patient_id.nunique() != 1:
            raise ValueError(f"Pair {pid} combines different patients")
        first.append(g.loc[g.group == negative, "sample_id"].iloc[0])
        second.append(g.loc[g.group == positive, "sample_id"].iloc[0])
    if len(first) < 3:
        raise ValueError("At least 3 complete pairs required")
    return first, second


def write_json(path, value):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")


def environment():
    packages = ["numpy", "pandas", "scipy", "scikit-learn", "matplotlib", "statsmodels"]
    return {"python": sys.version, "platform": platform.platform(),
            "packages": {p: importlib.metadata.version(p) for p in packages}}
