"""Cardinality and profile matching (method = 'cardinality') via HiGHS MILP."""
from __future__ import annotations

import warnings
import numpy as np
from scipy import sparse
from scipy.optimize import milp, LinearConstraint, Bounds

from . import _design as D
from ._distance import _wvar, _pooled_sd
from ._weights import mm_from_subclass


def _solve(c, A, lo, hi, integrality, lb, ub, time_limit, verbose):
    res = milp(c=-np.asarray(c, float),  # maximize
               constraints=LinearConstraint(sparse.csr_matrix(A), lo, hi),
               integrality=integrality, bounds=Bounds(lb, ub),
               options=dict(time_limit=float(time_limit), disp=bool(verbose)))
    if res.x is None:
        msg = res.message
        if "nfeasible" in msg:
            raise ValueError("the optimization problem is infeasible; try increasing `tols` or "
                             "using profile matching (ratio = NaN)")
        raise ValueError(f"the optimizer failed: {msg}")
    gap = getattr(res, "mip_gap", np.nan)
    from ._solverinfo import record
    if res.status == 1:
        record(problem="cardinality matching (MILP)", status="time limit",
               algorithm="HiGHS branch and bound", objective=float(-res.fun),
               mip_gap=gap, dual_bound=float(-getattr(res, "mip_dual_bound", np.nan)),
               time_limit=float(time_limit),
               message="incumbent returned; increase `time` for a proven optimum")
    else:
        record(problem="cardinality matching (MILP)", status="optimal",
               algorithm="HiGHS branch and bound", objective=float(-res.fun), mip_gap=gap,
               time_limit=float(time_limit), message="")
    return res


def cardinality_match(treat, X, estimand="ATT", tols=0.05, s_weights=None, ratio=1.0,
                      focal=None, tvals=None, time=120, verbose=False):
    n = len(treat)
    tvals = np.unique(treat) if tvals is None else tvals
    nt = len(tvals)
    if estimand == "ATE":
        match_type = "profile_ate"
    elif ratio is not None and np.isfinite(ratio):
        match_type = "cardinality"
    else:
        match_type = "profile_att"
    if match_type == "cardinality" and s_weights is not None and not np.allclose(s_weights, s_weights[0]):
        warnings.warn("sampling weights are ignored in the optimization with cardinality matching", UserWarning)
    if s_weights is None:
        sw = np.ones(n)
    else:
        sw = np.asarray(s_weights, float).copy()
        for g in tvals:
            m = treat == g
            sw[m] = m.sum() * sw[m] / sw[m].sum()
    if focal is None:
        focal = tvals[-1]
    k = X.shape[1]
    tols = np.broadcast_to(np.asarray(tols, float), (k,)).copy()
    if match_type == "profile_ate":
        use_count = nt == 2 and ratio is not None and np.isfinite(ratio)
        nv = n + nt + (1 if use_count else 0)
        obj = np.r_[np.ones(n), np.zeros(nt), [0.0] if use_count else []]
        target = (X * sw[:, None]).sum(0) / sw.sum()
        rows, lo, hi = [], [], []
        for i, g in enumerate(tvals):
            r = np.zeros(nv)
            r[:n] = sw * (treat == g)
            r[n + i] = -1
            rows.append(r); lo.append(0); hi.append(0)
        for i, g in enumerate(tvals):
            G = ((treat == g) * sw)[:, None] * X
            for j in range(k):
                r = np.zeros(nv)
                r[:n] = G[:, j]
                r[n + i] = -(target[j] + tols[j] / 2)
                rows.append(r); lo.append(-np.inf); hi.append(0)
                r2 = np.zeros(nv)
                r2[:n] = G[:, j]
                r2[n + i] = -(target[j] - tols[j] / 2)
                rows.append(r2); lo.append(0); hi.append(np.inf)
        if use_count:
            for i, g in enumerate(tvals):
                r = np.zeros(nv)
                r[:n] = (treat == g)
                r[n + nt] = -1 if g == focal else -ratio
                rows.append(r); lo.append(0); hi.append(0)
        group_n = np.array([(treat == g).sum() for g in tvals], float)
        lb = np.r_[np.zeros(n), np.ones(nt), [0.0] if use_count else []]
        ub = np.r_[np.ones(n), group_n,
                   [np.min(group_n / np.where(tvals == focal, 1, ratio))] if use_count else []]
        integ = np.r_[np.ones(n), np.zeros(nt), [1] if use_count else []]
        res = _solve(obj, np.array(rows), lo, hi, integ, lb, ub, time, verbose)
        weights = np.round(res.x[:n])
    elif match_type == "profile_att":
        nonf = np.nonzero(treat != focal)[0]
        n0 = len(nonf)
        tv_ = [g for g in tvals if g != focal]
        nv = n0 + len(tv_)
        obj = np.r_[np.ones(n0), np.zeros(len(tv_))]
        fm = treat == focal
        target = (X[fm] * sw[fm][:, None]).sum(0) / sw[fm].sum()
        rows, lo, hi = [], [], []
        for i, g in enumerate(tv_):
            r = np.zeros(nv)
            r[:n0] = sw[nonf] * (treat[nonf] == g)
            r[n0 + i] = -1
            rows.append(r); lo.append(0); hi.append(0)
            G = ((treat[nonf] == g) * sw[nonf])[:, None] * X[nonf]
            for j in range(k):
                r = np.zeros(nv)
                r[:n0] = G[:, j]
                r[n0 + i] = -(target[j] + tols[j])
                rows.append(r); lo.append(-np.inf); hi.append(0)
                r2 = np.zeros(nv)
                r2[:n0] = G[:, j]
                r2[n0 + i] = -(target[j] - tols[j])
                rows.append(r2); lo.append(0); hi.append(np.inf)
        lb = np.zeros(nv)
        ub = np.r_[np.ones(n0), np.full(len(tv_), np.inf)]
        integ = np.r_[np.ones(n0), np.zeros(len(tv_))]
        res = _solve(obj, np.array(rows), lo, hi, integ, lb, ub, time, verbose)
        weights = np.ones(n)
        weights[nonf] = np.round(res.x[:n0])
    else:  # cardinality
        if nt > 2:
            ratio = 1
        nv = n + 1
        obj = np.r_[np.ones(n), 0.0]
        rows, lo, hi = [], [], []
        for g in tvals:
            r = np.zeros(nv)
            r[:n] = (treat == g)
            r[n] = -1 if g == focal else -ratio
            rows.append(r); lo.append(0); hi.append(0)
        combs = [(a, b) for ii, a in enumerate(tvals) for b in tvals[ii + 1:]]
        for a, b in combs:
            if b == focal:
                a, b = b, a
            coef = ((treat == a).astype(float) - (treat == b) / ratio)[:, None] * X
            for j in range(k):
                r = np.zeros(nv)
                r[:n] = coef[:, j]
                r[n] = -tols[j]
                rows.append(r); lo.append(-np.inf); hi.append(0)
                r2 = np.zeros(nv)
                r2[:n] = coef[:, j]
                r2[n] = tols[j]
                rows.append(r2); lo.append(0); hi.append(np.inf)
        lb = np.zeros(nv)
        ub = np.r_[np.ones(n), min((treat == g).sum() for g in tvals)]
        integ = np.r_[np.ones(n), 0]
        res = _solve(obj, np.array(rows), lo, hi, integ, lb, ub, time, verbose)
        weights = np.round(res.x[:n])
    if match_type == "profile_att" and (ratio is None or not np.isfinite(ratio) or ratio != 1):
        for g in tvals:
            if g == focal:
                continue
            m = treat == g
            if weights[m].sum() > 0:
                weights[m] = weights[m] * weights[treat == focal].sum() / weights[m].sum()
    else:
        sizes = [(treat == g).sum() for g in tvals]
        small = tvals[int(np.argmin(sizes))]
        for g in tvals:
            if g == small:
                continue
            m = treat == g
            if weights[m].sum() > 0:
                weights[m] = weights[m] * weights[treat == small].sum() / weights[m].sum()
    return weights, res


def matchit2cardinality(ctx):
    est = ctx.estimand
    kw = ctx.kwargs
    treat = ctx.treat
    tvals = np.unique(treat)
    focal = kw.get("focal")
    if focal is None:
        focal = tvals.min() if est == "ATC" else tvals.max()
    ratio = ctx.ratio
    if ratio is not None and isinstance(ratio, float) and np.isnan(ratio):
        ratio = np.nan
    tols = kw.get("tols", 0.05)
    std_tols = kw.get("std_tols", True)
    time = kw.get("time", 120)
    X = D.covs_matrix(ctx.covs).values.astype(float)
    k = X.shape[1]
    tols = np.broadcast_to(np.asarray(tols, float), (k,)).copy() if np.ndim(tols) == 0 or len(np.atleast_1d(tols)) == k \
        else _expand_by_term(np.asarray(tols, float), ctx.covs)
    std_tols = np.broadcast_to(np.asarray(std_tols, bool), (k,)).copy() if np.ndim(std_tols) == 0 or len(np.atleast_1d(std_tols)) == k \
        else _expand_by_term(np.asarray(std_tols, bool), ctx.covs)
    sw = ctx.s_weights
    if std_tols.any():
        idx = np.nonzero(std_tols)[0]
        if est == "ATE":
            sds = _pooled_sd(X[:, idx], treat, sw, contribution="equal")
        else:
            fm = treat == focal
            sds = np.sqrt([_wvar(X[fm, j], None, None if sw is None else sw[fm]) for j in idx])
        for a, j in enumerate(idx):
            if sds[a] >= 1e-10:
                X[:, j] = X[:, j] / sds[a]
    n = len(treat)
    weights = np.zeros(n)
    keep = ~ctx.discarded
    ex = ctx.exact if ctx.exact is not None else np.zeros(n, np.int64)
    if ctx.exact is not None:
        cc = None
        for g in tvals:
            u = np.unique(ex[treat == g])
            cc = u if cc is None else np.intersect1d(cc, u)
        strata = cc
    else:
        strata = np.array([0])
    objs = []
    pair = -np.ones(n, np.int64) if ctx.mahcovs is not None else None
    nxt = 0
    for s in strata:
        e = np.nonzero(keep & (ex == s))[0]
        if not len(e):
            continue
        w_e, res = cardinality_match(treat[e], X[e], est, tols, None if sw is None else sw[e],
                                     ratio, focal, tvals, time, ctx.verbose)
        weights[e] = w_e
        objs.append(res)
        if pair is not None:
            if not (ratio is not None and np.isfinite(ratio) and float(ratio).is_integer()):
                raise ValueError("`ratio` must be a whole number when `mahvars` is specified")
            from ._optimal import Oracle, pair_match
            sel = e[w_e > 0]
            t_sel = treat[sel]
            fsel = 0 if est == "ATC" else 1
            rows = sel[t_sel == fsel]
            cols = sel[t_sel != fsel]
            o = Oracle(rows, cols, Z=np.ascontiguousarray(ctx.mahcovs, float))
            a, _ = pair_match(o, int(ratio))
            for i_loc in range(len(rows)):
                js = a[i_loc][a[i_loc] >= 0]
                if len(js):
                    pair[rows[i_loc]] = nxt
                    pair[cols[js]] = nxt
                    nxt += 1
    if not (np.asarray(weights) > 0).any():
        raise ValueError("no units were matched; the balance constraints cannot be met by any "
                         "nonempty sample. Try increasing `tols`")
    out = dict(weights=weights, obj=objs[0] if len(objs) == 1 else objs)
    if pair is not None:
        out["subclass"] = pair
        mm, fidx = mm_from_subclass(pair, (treat == (0 if est == "ATC" else 1)).astype(int), 1)
        out["match_matrix"] = mm
        out["focal_idx"] = fidx
    return out


def _expand_by_term(v, frame):
    out = []
    for j, c in enumerate(frame.columns):
        col = frame[c]
        import pandas as pd
        if isinstance(col.dtype, pd.CategoricalDtype) or D.is_text_dtype(col.dtype):
            out.extend([v[j]] * len(pd.Categorical(col).categories))
        else:
            out.append(v[j])
    return np.asarray(out)
