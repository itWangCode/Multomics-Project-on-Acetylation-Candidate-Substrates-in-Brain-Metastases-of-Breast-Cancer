"""Explicit statistical units, fixed risk direction, and multiplicity correction."""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy import stats
from .io import pair_columns


def bh(p):
    p = np.asarray(p, dtype=float)
    out = np.full(p.shape, np.nan)
    valid = np.isfinite(p)
    v = p[valid]
    if ((v < 0) | (v > 1)).any():
        raise ValueError("P-values must be within [0, 1]")
    if len(v):
        order = np.argsort(v)
        q = np.minimum.accumulate((v[order] * len(v) / np.arange(1, len(v) + 1))[::-1])[::-1]
        z = np.empty_like(v)
        z[order] = np.minimum(q, 1)
        out[valid] = z
    return out


def differential(expression, samples, paired):
    """Log2 scale contrasts; conventional t, not empirical-Bayes limma."""
    if paired:
        neg, pos = pair_columns(samples)
        a, b = expression[pos].to_numpy(), expression[neg].to_numpy()
        d = a - b
        effect = d.mean(axis=1)
        se = d.std(axis=1, ddof=1) / np.sqrt(len(pos))
        df = np.full(len(effect), len(pos) - 1)
        test = stats.ttest_rel(a, b, axis=1)
        # Exact/auto two-sided paired signed-rank sensitivity; ties handled by SciPy.
        wp = []
        for row in d:
            wp.append(1.0 if np.all(row == 0) else stats.wilcoxon(row, zero_method="wilcox").pvalue)
        method = "paired_t"
    else:
        if samples.patient_id.duplicated().any():
            raise ValueError("Welch comparison requires independent patients; use paired/repeated-measures design")
        pos = samples.loc[samples.group == "brain_metastasis", "sample_id"].tolist()
        neg = samples.loc[samples.group == "primary", "sample_id"].tolist()
        if min(len(pos), len(neg)) < 3:
            raise ValueError("Insufficient independent samples")
        a, b = expression[pos].to_numpy(), expression[neg].to_numpy()
        effect = a.mean(axis=1) - b.mean(axis=1)
        va, vb = a.var(axis=1, ddof=1) / len(pos), b.var(axis=1, ddof=1) / len(neg)
        se = np.sqrt(va + vb)
        df = (va + vb)**2 / (va**2 / (len(pos)-1) + vb**2 / (len(neg)-1))
        test = stats.ttest_ind(a, b, equal_var=False, axis=1)
        wp = [stats.mannwhitneyu(x, y, alternative="two-sided").pvalue for x, y in zip(a,b)]
        method = "welch_t"
    critical = stats.t.ppf(.975, df)
    p = np.asarray(test.pvalue)
    # Zero-variance unchanged genes are explicitly nonsignificant.
    p[(se == 0) & (effect == 0)] = 1
    result = pd.DataFrame({"gene": expression.index, "log2FC_BM_minus_primary": effect,
        "se": se, "ci95_low": effect-critical*se, "ci95_high": effect+critical*se,
        "t": test.statistic, "df": df, "p_value": p, "fdr_genome": bh(p),
        "sensitivity_p": wp, "sensitivity_fdr": bh(wp), "method": method,
        "n_BM": len(pos), "n_primary": len(neg)})
    return result.sort_values("p_value")


def percentile_expression(expression, universe):
    """Each sample ranked independently on a locked annotation gene universe."""
    if expression.index.has_duplicates or expression.columns.has_duplicates:
        raise ValueError("Rank expression requires unique gene and sample identifiers")
    if len(universe) == 0 or len(universe) != len(set(universe)):
        raise ValueError("Rank universe must contain unique genes")
    if not set(universe).issubset(expression.index):
        raise ValueError("Locked rank-universe genes missing")
    if not np.isfinite(expression.loc[universe].to_numpy(dtype=float)).all():
        raise ValueError("Nonfinite expression cannot be ranked for model inference")
    return expression.loc[universe].rank(axis=0, method="average", pct=True)


def rank_module(ranks, genes, min_coverage=.8):
    genes = sorted(set(genes))
    if not genes:
        raise ValueError("Empty signature")
    present = sorted(set(genes).intersection(ranks.index))
    if len(present) / len(genes) < min_coverage:
        raise ValueError(f"Insufficient signature coverage: {len(present)}/{len(genes)}")
    return ranks.loc[present].mean(axis=0), present


def cindex(time, status, risk):
    """Harrell concordance; larger input risk always means earlier event."""
    t, e, r = map(np.asarray, (time, status, risk))
    if any(a.ndim != 1 for a in (t, e, r)) or not len(t) == len(e) == len(r):
        raise ValueError("Time, event and risk must be aligned vectors")
    if not all(np.isfinite(a).all() for a in (t, e, r)) or (t <= 0).any() or not set(np.unique(e)).issubset({0, 1}):
        raise ValueError("Invalid survival endpoint/risk values")
    concordant, comparable = 0., 0
    for i in range(len(t)):
        if e[i] != 1:
            continue
        # An event is observed before a censoring at the same recorded time.
        # Event/event time ties are not ordered; event/censor ties are comparable.
        j = np.flatnonzero((t > t[i]) | ((t == t[i]) & (e == 0)))
        comparable += len(j)
        concordant += np.sum(r[i] > r[j]) + .5*np.sum(r[i] == r[j])
    return concordant / comparable if comparable else float("nan")


def ora(pathways, selected, universe):
    """Measured background only. Each direction is a separate exploratory family."""
    universe, selected = set(universe), set(selected) & set(universe)
    rows = []
    for name, members in pathways.items():
        m = set(members) & universe
        if not 10 <= len(m) <= 500:
            continue
        hit = selected & m
        p = stats.hypergeom.sf(len(hit)-1, len(universe), len(m), len(selected))
        rows.append((name, len(hit), len(m), len(selected), len(universe), p, ";".join(sorted(hit))))
    out = pd.DataFrame(rows, columns=["pathway", "overlap", "measured_pathway_size", "selected_size", "universe_size", "p_value", "genes"])
    out["fdr"] = bh(out.p_value)
    return out.sort_values("p_value")
