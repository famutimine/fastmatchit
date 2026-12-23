"""Exact matching and coarsened exact matching (CEM), incl. k2k."""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import _design as D
from ._weights import weights_from_subclass, weights_from_mm, subclass_from_mm


def _exactify(frame):
    """Integer codes of the joint levels (sorted like R's factor of pasted labels)."""
    return D.exact_codes(frame)


def _common_strata(codes, treat):
    groups = [np.unique(codes[treat == t]) for t in np.unique(treat)]
    cc = groups[0]
    for g in groups[1:]:
        cc = np.intersect1d(cc, g)
    return cc


def matchit2exact(ctx):
    est = ctx.estimand
    if ctx.covs.shape[1] == 0:
        raise ValueError("covariates must be specified in the input formula to use exact matching")
    codes = _exactify(ctx.covs)
    cc = _common_strata(codes, ctx.treat)
    if len(cc) == 0:
        raise ValueError("no exact matches were found")
    pos = np.searchsorted(cc, codes)
    pos = np.clip(pos, 0, len(cc) - 1)
    sub = np.where(cc[pos] == codes, pos, -1).astype(np.int64)
    w = weights_from_subclass(sub, ctx.treat, est, ctx.s_weights)
    return dict(subclass=sub, weights=w)


# ------------------------------------------------------------------ CEM

def _nclass_sturges(x):
    return int(np.ceil(np.log2(len(x)) + 1))


def _signif(x, digits=5):
    x = np.asarray(x, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        mag = np.where(x == 0, 0, np.floor(np.log10(np.abs(x))))
    f = 10.0 ** (digits - 1 - mag)
    return np.round(x * f) / f


def _nclass_fd(x, digits=5):
    xs = _signif(x, digits)
    h = 2 * (np.quantile(xs, 0.75) - np.quantile(xs, 0.25))
    if h == 0:
        xs = np.sort(xs)
        al = 0.25
        while h == 0 and (al := al / 2) >= 1 / 512:
            h = (np.quantile(xs, 1 - al) - np.quantile(xs, al)) / (1 - 2 * al)
    if h > 0:
        return max(1, int(np.ceil((x.max() - x.min()) / (h * len(x) ** (-1 / 3)))))
    return 1


def _nclass_scott(x):
    h = 3.5 * np.sqrt(np.var(x, ddof=1)) * len(x) ** (-1 / 3)
    if h > 0:
        return max(1, int(np.ceil((x.max() - x.min()) / h)))
    return 1


def _numeric_ranges(frame):
    """Validate large float columns in cache-sized blocks, retaining extrema.

    The API checks results in formula order to preserve the first error.
    NumPy minimum and maximum propagate NaN even across block boundaries.
    """
    cols = {c: frame[c].to_numpy() for c in frame.columns
            if frame[c].dtype == np.dtype("float64")}
    ranges = {c: (np.inf, -np.inf) for c in cols}
    for lo in range(0, len(frame), 8192):
        for c, v in cols.items():
            part = v[lo:lo + 8192]
            low, high = ranges[c]
            ranges[c] = np.minimum(low, part.min()), np.maximum(high, part.max())
    return ranges


def cem_strata(treat, X: pd.DataFrame, cutpoints="sturges", grouping=None, ranges=None):
    """Coarsen and exact-match; returns stratum index (-1 = unmatched)."""
    X = X.copy(deep=False)
    for c in X.columns:
        if isinstance(X[c].dtype, pd.CategoricalDtype) and X[c].cat.ordered:
            X[c] = X[c].cat.codes
    is_num = {c: pd.api.types.is_numeric_dtype(X[c]) and not isinstance(X[c].dtype, pd.CategoricalDtype)
              for c in X.columns}
    grouping = dict(grouping or {})
    for g, groups in list(grouping.items()):
        if g not in X.columns:
            continue
        x = X[g].astype(str).values.copy()
        for grp in groups:
            grp = [str(v) for v in grp]
            x[np.isin(x, grp)] = grp[0]
        X[g] = x
        is_num[g] = False
    if not isinstance(cutpoints, dict):
        cutpoints = {c: cutpoints for c in X.columns if is_num[c]}
    cutpoints = {k: v for k, v in cutpoints.items() if k in X.columns and k not in grouping}
    bad = [k for k in cutpoints if not is_num[k]]
    if bad:
        raise ValueError(f"cutpoints were specified for non-numeric variables: {bad}")
    drop = []
    for c, cp in list(cutpoints.items()):
        if cp is None:
            cutpoints[c] = "sturges"
        elif isinstance(cp, float) and np.isnan(cp):
            is_num[c] = False
        elif np.isscalar(cp) and not isinstance(cp, str):
            if cp == 0:
                is_num[c] = False
            elif cp == 1:
                drop.append(c)
    for c in drop:
        X = X.drop(columns=c)
        is_num.pop(c, None)
    if X.shape[1] == 0:
        return np.zeros(len(treat), np.int64)
    ranges = {} if ranges is None else ranges
    digits = []
    for c in X.columns:
        if not is_num.get(c, False):
            codes, levels = pd.factorize(X[c], sort=True)
            # Reserve a distinct, lowest digit for the missing-value sentinel.
            if np.any(codes < 0):
                codes += 1
                radix = len(levels) + 1
            else:
                radix = len(levels)
            dtype = np.min_scalar_type(max(0, radix - 1))
            digits.append((codes.astype(dtype, copy=False), None, radix))
            del codes
            continue
        x = np.asarray(X[c], float)
        bins = cutpoints.get(c, "sturges")
        if isinstance(bins, str):
            b = bins.lower()
            if b.startswith("q") and b[1:].replace(".", "").isdigit():
                q = float(b[1:])
                bins = np.quantile(x, np.arange(1 / q, 1 - 1 / q + 1e-12, 1 / q))
            else:
                bins = {"sturges": _nclass_sturges, "fd": _nclass_fd, "scott": _nclass_scott}[b](x)
        if np.isscalar(bins):
            k = int(bins)
            low, high = ranges[c] if c in ranges else (x.min(), x.max())
            breaks = np.linspace(low, high, k + 1)
            breaks[0], breaks[-1] = -np.inf, np.inf
        else:
            breaks = np.r_[-np.inf, np.unique(np.asarray(bins, float)), np.inf]
        # Reuse float columns where possible. Materialize bin numbers for a
        # small row block, preserving searchsorted's right boundary rule.
        # Legacy fractional counts can truncate to zero. Their sole edge
        # makes the column constant. A zero radix would erase the prefix.
        digits.append((x, breaks, max(1, len(breaks) - 1)))

    codes, size = _joint_codes(digits, len(treat))
    both = np.bincount(codes[treat == 1], minlength=size) > 0
    both &= np.bincount(codes[treat == 0], minlength=size) > 0
    if not both.any():
        raise ValueError("no units were matched; try coarsening the variables further or decrease the number of variables to match on")
    labels = np.cumsum(both, dtype=np.int64) - 1
    labels[~both] = -1
    return labels[codes]


def _joint_codes(digits, n):
    """Lexicographic CEM codes without sorting every intermediate prefix."""
    key = np.zeros(n, dtype=np.int64)
    capacity = 1 << 63
    start = 0
    width = 1
    while start < len(digits):
        end = start
        while end < len(digits):
            radix = int(digits[end][2])
            if width * radix > capacity:
                break
            width *= radix
            end += 1
        if end == start:
            raise OverflowError("CEM stratum cardinality exceeds int64 capacity")
        batch = digits[start:end]
        for lo in range(0, n, 8192):
            block = key[lo:lo + 8192]
            for x, edges, radix in batch:
                v = x[lo:lo + 8192]
                block *= radix
                if edges is None:
                    block += v
                elif len(edges) <= 5 and not np.isnan(edges).any():
                    # For a few bins use comparisons on contiguous blocks.
                    # Inputs are finite by the public API's validation.
                    for edge in edges[1:-1]:
                        block += v >= edge
                else:
                    block += np.searchsorted(edges[1:-1], v, side="right")
        # Compress only when the next digit could overflow, or at the end.
        # Sorted compression preserves the prefix order and hence labels.
        key, levels = pd.factorize(key, sort=True)
        key = key.astype(np.int64, copy=False)
        width = len(levels)
        del levels
        start = end
    return key, width


def _pairwise(A, B, method, p=2):
    from scipy.spatial.distance import cdist
    m = {"euclidean": "euclidean", "maximum": "chebyshev", "manhattan": "cityblock",
         "canberra": "canberra", "binary": "jaccard", "minkowski": "minkowski"}[method]
    if m == "minkowski":
        return cdist(A, B, m, p=p)
    if m == "jaccard":
        return cdist(A != 0, B != 0, m)
    return cdist(A, B, m)


def matchit2cem(ctx):
    est = ctx.estimand
    if ctx.covs.shape[1] == 0:
        raise ValueError("covariates must be specified in the input formula to use coarsened exact matching")
    kw = ctx.kwargs
    strat = cem_strata(ctx.treat, ctx.covs, kw.get("cutpoints", "sturges"), kw.get("grouping"),
                       getattr(ctx, "cem_ranges", None))
    if not kw.get("k2k", False):
        w = weights_from_subclass(strat, ctx.treat, est, ctx.s_weights)
        return dict(subclass=strat, weights=w)
    from ._nearest import nn_match
    from ._distance import transform_covariates, MATCHIT_DISTANCES
    focal = 0 if est == "ATC" else 1
    t01 = (ctx.treat == focal).astype(np.int8)
    n = len(t01)
    method = kw.get("k2k_method", "mahalanobis")
    mpower = kw.get("mpower", 2)
    if method == "minkowski" and mpower == 2:
        method = "euclidean"
    m_order = ctx.m_order or "data"
    Xm = D.covs_matrix(ctx.covs, factor_scale=1 / np.sqrt(2)).values
    nf = int(t01.sum())
    ratio = np.ones(nf, np.int64)
    eligible = strat >= 0
    if method is None or method in MATCHIT_DISTANCES:
        if method is None:
            M = np.zeros((n, 1))
        else:
            M = transform_covariates(Xm, method, treat=ctx.treat, s_weights=ctx.s_weights)
        mm, fidx = nn_match(t01, eligible, ratio, 1, m_order, mahcovs=M,
                            strata=np.where(strat >= 0, strat, 0), rng=ctx.rng)
    else:
        X = transform_covariates(Xm, "euclidean")
        fidx = np.nonzero(t01 == 1)[0]
        mm = -np.ones((nf, 1), np.int64)
        frow = -np.ones(n, np.int64)
        frow[fidx] = np.arange(nf)
        for s in np.unique(strat[strat >= 0]):
            e = np.nonzero(strat == s)[0]
            tr = e[t01[e] == 1]
            co = e[t01[e] == 0]
            Dm = _pairwise(X[tr], X[co], method, mpower)
            sub_t = np.r_[np.ones(len(tr), np.int8), np.zeros(len(co), np.int8)]
            mm_s, _ = nn_match(sub_t, np.ones(len(e), bool), np.ones(len(tr), np.int64), 1, m_order,
                               distance_mat=Dm, rng=ctx.rng)
            loc = np.r_[tr, co]
            mm[frow[tr], 0] = np.where(mm_s[:, 0] >= 0, loc[np.clip(mm_s[:, 0], 0, None)], -1)
    sub = subclass_from_mm(mm, fidx, n)
    w = weights_from_mm(mm, fidx, t01)
    return dict(subclass=sub, weights=w, match_matrix=mm, focal_idx=fidx)
