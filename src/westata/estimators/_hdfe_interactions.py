"""Alternating orthogonal projections for Stata-style absorbed interactions."""

import re

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from westata.results.base import StataResults


def _nested(a, b):
    return pd.Series(b).groupby(a).nunique().max() == 1


def _components(a, b):
    graph = csr_matrix((np.ones(len(a)), (a, b + a.max() + 1)), shape=(a.max() + b.max() + 2,) * 2)
    return connected_components(graph, directed=False, return_labels=False)


def _terms(spec):
    for term in re.split(r"[+\s]+", spec.strip()):
        parts = re.split("##?", term)
        groups = tuple(p.removeprefix("i.") for p in parts if not p.startswith("c."))
        slopes = [p[2:] for p in parts if p.startswith("c.")]
        if not groups or len(slopes) > 1 or ("##" in term and (not slopes or len(parts) != 2)):
            raise ValueError(f"Unsupported absorbed term: {term}")
        if not slopes or "##" in term:
            yield groups, None
        if slopes:
            yield groups, slopes[0]


def fit_interactions(formula, data, cov_type, clusters, ssc, level):
    if clusters and len(clusters) != 1:
        raise NotImplementedError("Interaction absorption supports one cluster dimension")
    main, spec = formula.split("|")
    dep, rhs = main.split("~")
    dep = dep.strip()
    names = [s.strip() for s in rhs.split("+")]
    for name in names:
        if name not in data and re.fullmatch(r"c\.\w+#c\.\w+", name):
            left, right = name.split("#")
            data[name] = data[left[2:]].astype(float) * data[right[2:]].astype(float)
    terms = list(dict.fromkeys(_terms(spec)))
    cols = [dep, *names, *(clusters or [])]
    for groups, slope in terms:
        cols.extend(groups)
        if slope:
            cols.append(slope)
    d = data.dropna(subset=cols)
    initial = len(d)
    while True:
        if d.empty:
            raise ValueError("No observations after removing missing values and singletons")
        codes = {
            g: d.groupby(list(g), observed=True, sort=False).ngroup().to_numpy() for g, _ in terms
        }
        keep = np.ones(len(d), bool)
        for g, s in terms:
            if s is None:
                keep &= np.bincount(codes[g])[codes[g]] > 1
        if keep.all():
            break
        d = d.loc[keep]
    n = len(d)
    rows = np.arange(n)
    cluster = pd.factorize(d[clusters[0]])[0] if clusters else None
    intercepts = [codes[g] for g, s in terms if s is None]
    if not intercepts:
        raise ValueError("Include at least one categorical fixed effect")
    projections = []
    previous = []
    nested_groups = {
        g for g, s in terms if s is None and cluster is not None and _nested(codes[g], cluster)
    }
    nested = sum(codes[g].max() + 1 for g in nested_groups)
    absorbed = 0
    for g, s in terms:
        a = codes[g]
        size = a.max() + 1
        w = np.ones(n)
        if s is None:
            if g not in nested_groups:
                redundant = max((_components(a, b) for b in previous), default=int(nested > 0))
                absorbed += size - redundant
                previous.append(a)
        else:
            w = d[s].to_numpy(float, copy=True)
            # Center only when the group intercepts are already in the FE span.
            if any(_nested(b, a) for b in intercepts):
                w -= (np.bincount(a, w) / np.bincount(a))[a]
            absorbed += np.count_nonzero(np.bincount(a, w * w))
        norm = np.sqrt(np.bincount(a, w * w))[a]
        p = csr_matrix((w / np.where(norm == 0, 1, norm), (rows, a)), shape=(n, size))
        projections.append(p)
    raw = d[[dep, *names]].to_numpy(float)
    z = raw.copy()
    scales = np.maximum(np.linalg.norm(z, axis=0), 1e-30)
    for _ in range(10000):
        error = 0.0
        for p in projections:
            delta = p.T @ z
            error = max(error, float(np.max(np.linalg.norm(delta, axis=0) / scales)))
            z -= p @ delta
        if error < 1e-11:
            break
    else:
        raise RuntimeError("Absorbed projections did not converge")
    y, x = z[:, 0], z[:, 1:]
    k = len(names)
    b, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    if rank < k or np.any(np.linalg.norm(x, axis=0) < 1e-10 * scales[1:]):
        raise ValueError("Regressors are collinear after absorption")
    u = y - x @ b
    means = raw.mean(axis=0)
    bread = np.linalg.inv(x.T @ x)
    transform = np.vstack([np.eye(k), -means[1:]])
    df = n - k - absorbed - int(nested > 0)
    if df <= 0:
        raise ValueError("No residual degrees of freedom")
    extra = {}
    if cov_type == "nonrobust":
        cov = transform @ bread @ transform.T
        cov[-1, -1] += 1 / n
        cov *= u @ u / df
    else:
        influence = np.column_stack((x @ bread, np.zeros(n)))
        influence[:, -1] = 1 / n - influence[:, :k] @ means[1:]
        influence *= u[:, None]
        factor = 1.0
        if cluster is not None:
            count = cluster.max() + 1
            if count < 2:
                raise ValueError("At least two clusters required")
            influence = csr_matrix((np.ones(n), (cluster, rows))) @ influence
            if ssc is None or ssc.adj:
                factor = (n - 1) / df
            if ssc is None or ssc.cluster_adj:
                factor *= count / (count - 1)
            df = min(df, count - 1)
            extra = {"N_clust": count, "clustvar": clusters[0]}
        elif cov_type == "HC1" and (ssc is None or ssc.adj):
            factor = n / df
        cov = influence.T @ influence * factor
    total = raw[:, 0] - means[0]
    return StataResults(
        params=np.r_[b, means[0] - means[1:] @ b],
        param_names=[*names, "_cons"],
        cov=cov,
        resid=u,
        fittedvalues=raw[:, 0] - u,
        nobs=n,
        df_resid=df,
        df_model=k,
        model_name="reghdfe",
        cov_type=cov_type,
        level=level,
        model_data=d,
        e={
            "r2": 1 - u @ u / (total @ total),
            "r2_within": 1 - u @ u / (y @ y),
            "df_a": absorbed,
            "depvar": dep,
            "df_a_nested": nested,
            "num_singletons": initial - n,
            "absvars": spec.strip(),
            **extra,
        },
    )
