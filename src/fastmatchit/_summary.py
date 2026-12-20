"""Balance statistics: port of MatchIt's summary.matchit()."""
from __future__ import annotations

import numpy as np
import pandas as pd
from numba import njit

from . import _design as D
from ._distance import _wvar, _pooled_sd

SQEPS = np.sqrt(np.finfo(float).eps)


def _wm(x, w):
    sw = w.sum()
    return np.sum(x * w) / sw if sw > 0 else np.nan


def smd_denom(x, t, s_weights, s_d_denom, bin_var):
    i1, i0 = t == 1, t == 0
    if s_d_denom == "treated":
        std = np.sqrt(_wvar(x[i1], bin_var, s_weights[i1]))
    elif s_d_denom == "control":
        std = np.sqrt(_wvar(x[i0], bin_var, s_weights[i0]))
    else:
        std = _pooled_sd(x, t, s_weights, bin_var=bin_var, contribution="equal")[0]
    if not np.isfinite(std) or std < SQEPS:
        std = _pooled_sd(x, t, s_weights, bin_var=bin_var)[0]
    return std


def _cumsum_prob(x):
    s = np.cumsum(x)
    return s / s[-1]


def qqsum(x, t, w, standardize=False):
    x = np.asarray(x, float)
    t = np.asarray(t)
    w = np.asarray(w, float)
    u = np.unique(x)
    if len(u) == 2 and np.all((x == 0) | (x == 1)):
        t1 = t == t[0]
        e = abs(_wm(x[t1], w[t1]) - _wm(x[~t1], w[~t1]))
        return e, e
    w = w.copy()
    for g in np.unique(t):
        m = t == g
        w[m] = w[m] / w[m].sum()
    o = np.argsort(x, kind="stable")
    xo, wo, to = x[o], w[o], t[o]
    t1 = to == to[0]
    if standardize:
        ww = wo.copy()
        ww[t1] = -ww[t1]
        cs = np.abs(np.cumsum(ww))
        keep = np.r_[np.diff(xo) != 0, True]
        e = cs[keep]
    else:
        w1, w0 = wo[t1], wo[~t1]
        x1, x0 = xo[t1][w1 > 0], xo[~t1][w0 > 0]
        w1, w0 = w1[w1 > 0], w0[w0 > 0]
        n1, n0 = len(w1), len(w0)
        if n1 < n0:
            if len(u) <= 5:
                p0 = np.array([_wm((x0 == uu).astype(float), w0) for uu in u])
                c0 = np.r_[0, _cumsum_prob(p0)]
                idx = np.searchsorted(c0, _cumsum_prob(w1), side="right") - 1
                idx = np.clip(idx, 0, len(u) - 1)
                x0 = u[idx]
            else:
                x0 = _approx_constant(_cumsum_prob(w0), x0, _cumsum_prob(w1))
        elif n1 > n0:
            if len(u) <= 5:
                p1 = np.array([_wm((x1 == uu).astype(float), w1) for uu in u])
                c1 = np.r_[0, _cumsum_prob(p1)]
                idx = np.searchsorted(c1, _cumsum_prob(w0), side="right") - 1
                idx = np.clip(idx, 0, len(u) - 1)
                x1 = u[idx]
            else:
                x1 = _approx_constant(_cumsum_prob(w1), x1, _cumsum_prob(w0))
        e = np.abs(x1 - x0)
    return float(np.mean(e)), float(np.max(e))


def _approx_constant(xp, yp, xout):
    # R approx(method = "constant", rule = 2, ties = "ordered"): left-continuous step
    idx = np.searchsorted(xp, xout, side="right") - 1
    idx = np.clip(idx, 0, len(yp) - 1)
    out = yp[idx]
    # exact matches at knots take the knot value; below first knot -> first value (rule 2)
    out[xout < xp[0]] = yp[0]
    return out


@njit(cache=True)
def _pairdist_sub(x, t, s):
    o = np.argsort(s, kind="mergesort")
    n = o.shape[0]
    total = 0.0
    npairs = 0.0
    i = 0
    while i < n:
        if s[o[i]] < 0:
            i += 1
            continue
        end = i + 1
        while end < n and s[o[end]] == s[o[i]]:
            end += 1
        n1 = 0.0
        for a in range(i, end):
            if t[o[a]] == 1:
                n1 += 1
        n0 = (end - i) - n1
        if n1 > 0 and n0 > 0:
            if n1 * n0 <= 256:
                for a in range(i, end):
                    if t[o[a]] != 1:
                        continue
                    for b in range(i, end):
                        if t[o[b]] == 1:
                            continue
                        total += abs(x[o[a]] - x[o[b]])
            else:
                xs = np.empty(end - i)
                ts = np.empty(end - i, np.int64)
                for a in range(i, end):
                    xs[a - i] = x[o[a]]
                    ts[a - i] = t[o[a]]
                oo = np.argsort(xs)
                s1 = 0.0
                s0 = 0.0
                c1 = 0.0
                c0 = 0.0
                for q in range(oo.shape[0]):
                    v = xs[oo[q]]
                    if ts[oo[q]] == 1:
                        total += c0 * v - s0
                        c1 += 1
                        s1 += v
                    else:
                        total += c1 * v - s1
                        c0 += 1
                        s0 += v
            npairs += n1 * n0
        i = end
    if npairs == 0:
        return 0.0
    return total / npairs


def pair_dist(x, t, subclass=None, mm=None, focal_idx=None, std=None):
    if subclass is not None:
        mp = _pairdist_sub(np.asarray(x, float), np.asarray(t, np.int64), np.asarray(subclass, np.int64))
    elif mm is not None:
        xt = x[focal_idx][:, None]
        xc = np.where(mm >= 0, x[np.clip(mm, 0, None)], np.nan)
        d = np.abs(xt - xc)
        mp = np.nanmean(d) if np.isfinite(d).any() else np.nan
    else:
        return np.nan
    if std is not None and abs(mp) > 1e-8:
        return mp / std
    return mp


STD_NAMES = ["Means Treated", "Means Control", "Std. Mean Diff.", "Var. Ratio", "eCDF Mean",
             "eCDF Max", "Std. Pair Dist."]
RAW_NAMES = ["Means Treated", "Means Control", "Mean Diff.", "Var. Ratio", "eQQ Mean",
             "eQQ Max", "Pair Dist."]


def bal1var(x, t, ww=None, s_weights=None, subclass=None, mm=None, focal_idx=None,
            s_d_denom="treated", standardize=False, compute_pair_dist=True):
    x = np.asarray(x, float)
    un = ww is None
    ww = s_weights if un else ww * s_weights
    bin_var = bool(np.all((x == 0) | (x == 1)))
    out = np.full(7, np.nan)
    i1, i0 = t == 1, t == 0
    too_small = (ww[i1] != 0).sum() < 2 and (ww[i0] != 0).sum() < 2
    out[0] = _wm(x[i1], ww[i1])
    out[1] = _wm(x[i0], ww[i0])
    md = out[0] - out[1]
    if standardize and abs(md) > SQEPS:
        if not too_small:
            std = smd_denom(x, t, s_weights, s_d_denom, bin_var)
            out[2] = md / std
            if not un and compute_pair_dist:
                out[6] = pair_dist(x, t, subclass, mm, focal_idx, std)
    else:
        out[2] = md
        if not un and compute_pair_dist:
            out[6] = pair_dist(x, t, subclass, mm, focal_idx)
    if bin_var:
        out[4] = out[5] = abs(md)
    elif not too_small:
        v1, v0 = _wvar(x[i1], bin_var, ww[i1]), _wvar(x[i0], bin_var, ww[i0])
        with np.errstate(divide="ignore", invalid="ignore"):   # zero control variance: Inf/NaN as in R
            out[3] = np.float64(v1) / np.float64(v0)
        out[4], out[5] = qqsum(x, t, ww, standardize=standardize)
    return out


def sample_sizes(treat, weights, discarded=None, s_weights=None):
    n = len(treat)
    discarded = np.zeros(n, bool) if discarded is None else discarded
    sw = np.ones(n) if s_weights is None else s_weights
    w = weights * sw
    t1 = treat == 1

    def ess(v):
        return v.sum() ** 2 / np.sum(v ** 2) if np.sum(v ** 2) > 0 else 0.0

    rows = {
        "All (ESS)": [ess(sw[~t1]), ess(sw[t1])],
        "All": [(~t1).sum(), t1.sum()],
        "Matched (ESS)": [ess(w[~t1]), ess(w[t1])],
        "Matched": [((~t1) & (w > 0)).sum(), (t1 & (w > 0)).sum()],
        "Unmatched": [((~t1) & (w == 0) & ~discarded).sum(), (t1 & (w == 0) & ~discarded).sum()],
        "Discarded": [((~t1) & discarded).sum(), (t1 & discarded).sum()],
    }
    return pd.DataFrame(rows, index=["Control", "Treated"]).T.astype(float)


def _process_X(m, addlvariables=None, data=None):
    X = D.covs_matrix(m.X) if m.X is not None and m.X.shape[1] else pd.DataFrame(index=m.index)
    if addlvariables is None:
        return X
    data = m.data if data is None else data
    if isinstance(addlvariables, str):
        fr = D.model_frame(addlvariables.strip().lstrip("~"), data)
    elif isinstance(addlvariables, pd.DataFrame):
        fr = addlvariables
    else:
        fr = data[list(addlvariables)]
    add = D.covs_matrix(fr)
    add = add[[c for c in add.columns if c not in X.columns]]
    return pd.concat([X, add.set_index(X.index)], axis=1)


class SummaryMatchIt:
    """Result of :meth:`MatchIt.summary`."""

    def __init__(self, sum_all, sum_matched, reduction, nn, sum_subclass=None, qn=None,
                 method=None):
        self.sum_all = sum_all
        self.sum_matched = sum_matched
        self.reduction = reduction
        self.nn = nn
        self.sum_subclass = sum_subclass
        self.qn = qn
        self.method = method

    # R-ish aliases
    @property
    def sum_across(self):
        return self.sum_matched

    def plot(self, stat="smd", abs=True, var_order="data", threshold=None, drop_distance=False, **kw):
        """Love plot. stat: 'smd', 'var_ratio', 'ecdf_mean' or 'ecdf_max'."""
        from ._plot import love_plot
        return love_plot(self, stat=stat, abs=abs, var_order=var_order, threshold=threshold,
                         drop_distance=drop_distance, **kw)

    def __repr__(self):
        out = []
        with pd.option_context("display.width", 200, "display.max_columns", 20,
                               "display.float_format", lambda v: f"{v:.4f}"):
            if self.sum_all is not None:
                out.append("Summary of Balance for All Data:")
                out.append(self.sum_all.drop(columns=[c for c in self.sum_all.columns if c.endswith("Pair Dist.")],
                                             errors="ignore").to_string())
                out.append("")
            if self.sum_subclass is not None:
                for k, v in self.sum_subclass.items():
                    out.append(f"Summary of Balance by Subclass: {k}")
                    out.append(v.to_string())
                    out.append("")
            if self.sum_matched is not None:
                lab = "Summary of Balance Across Subclasses" if self.method == "subclass" else \
                    "Summary of Balance for Matched Data:"
                out.append(lab)
                out.append(self.sum_matched.dropna(axis=1, how="all").to_string())
                out.append("")
            if self.reduction is not None:
                out.append("Percent Balance Improvement:")
                with pd.option_context("display.float_format", lambda v: f"{v:.1f}"):
                    out.append(self.reduction.to_string())
                out.append("")
            if self.qn is not None:
                out.append("Sample Sizes by Subclass:")
                out.append(self.qn.to_string())
                out.append("")
            out.append("Sample Sizes:")
            with pd.option_context("display.float_format", lambda v: f"{v:.2f}".rstrip("0").rstrip(".")):
                out.append(self.nn.to_string())
        return "\n".join(out)

    def _repr_html_(self):
        parts = []
        if self.sum_all is not None:
            parts.append("<b>Summary of Balance for All Data</b>" + self.sum_all.round(4).to_html())
        if self.sum_matched is not None:
            parts.append("<b>Summary of Balance for Matched Data</b>" + self.sum_matched.round(4).to_html())
        if self.reduction is not None:
            parts.append("<b>Percent Balance Improvement</b>" + self.reduction.round(1).to_html())
        parts.append("<b>Sample Sizes</b>" + self.nn.round(2).to_html())
        return "".join(parts)


def summary_matchit(m, interactions=False, addlvariables=None, standardize=True, data=None,
                    pair_dist=True, un=True, improvement=False, subclass=False):
    is_subclass_method = m.method == "subclass"
    if is_subclass_method and pair_dist is True:
        pair_dist = False
    lazy = addlvariables is None and not interactions and m.X is not None and m.X.shape[1] > 0
    if lazy:
        # columns are built one at a time (no full covariate matrix in memory)
        lazy_cols = D.covs_columns(m.X)
        X = pd.DataFrame(index=m.index[:0], columns=[c for c, _ in lazy_cols])
    else:
        X = _process_X(m, addlvariables, data)
    t = m.treat.values.astype(np.int64)
    w = m.weights.values
    sw = np.ones(len(t)) if m.s_weights is None else m.s_weights.values
    no_x = X.shape[1] == 0
    if no_x:
        X = pd.DataFrame({".1": np.ones(len(t))}, index=m.index)
    matched = m.method is not None
    un = un or not matched
    sdd = {"ATT": "treated", "ATC": "control", "ATE": "pooled"}[m.estimand] if standardize else None
    names = STD_NAMES if standardize else RAW_NAMES
    sub = None
    if m.subclass is not None:
        sub = np.asarray(m.subclass.cat.codes, np.int64)
    mm = getattr(m, "_mm", None) if sub is None else None
    fidx = getattr(m, "_focal_idx", None)
    cols = list(X.columns)
    if lazy:
        vars_ = list(lazy_cols)
    else:
        Xv = X.values.astype(float)
        vars_ = [(c, (lambda j=j: Xv[:, j])) for j, c in enumerate(cols)]
    if not no_x and interactions:
        k = len(cols)
        for i in range(k):
            for j in range(i, k):
                x2 = Xv[:, i] * Xv[:, j]
                if np.all(np.abs(x2) < SQEPS) or np.all(np.abs(x2 - Xv[:, i]) < SQEPS):
                    continue
                nm = f"{cols[i]}\u00b2" if i == j else f"{cols[i]} * {cols[j]}"
                vars_.append((nm, (lambda x2=x2: x2)))
    if m.distance is not None:
        vars_ = [("distance", (lambda: m.distance.values))] + vars_
    if no_x:
        vars_ = [v for v in vars_ if v[0] != ".1"]

    sum_all = sum_matched = red = None
    if un:
        rows = [bal1var(x(), t, None, sw, standardize=standardize, s_d_denom=sdd) for _, x in vars_]
        sum_all = pd.DataFrame(rows, index=[v[0] for v in vars_], columns=names)
    if matched:
        rows = [bal1var(x(), t, w, sw, subclass=sub, mm=mm, focal_idx=fidx, standardize=standardize,
                        s_d_denom=sdd, compute_pair_dist=pair_dist) for _, x in vars_]
        sum_matched = pd.DataFrame(rows, index=[v[0] for v in vars_], columns=names)
    if matched and un and improvement:
        sa = sum_all.iloc[:, 2:6].abs().values
        sm = sum_matched.iloc[:, 2:6].abs().values
        with np.errstate(divide="ignore", invalid="ignore"):
            r = 100 * (sa - sm) / sa
            if not is_subclass_method:
                vr_a, vr_m = np.abs(np.log(sa[:, 1])), np.abs(np.log(sm[:, 1]))
                r[:, 1] = 100 * (vr_a - vr_m) / vr_a
        r[(sa == 0) & (sm == 0)] = 0
        r[(sa == 0) & (sm > 0)] = -np.inf
        red = pd.DataFrame(r, index=sum_all.index, columns=names[2:6])
    if sum_all is not None and not is_subclass_method:
        pass
    nn = sample_sizes(t, w, m.discarded.values, None if m.s_weights is None else sw)

    sum_sub = qn = None
    if is_subclass_method:
        qn = _qn(t, sub, m.discarded.values)
        which = []
        levels = list(range(len(m.subclass.cat.categories)))
        if subclass is True:
            which = levels
        elif subclass not in (False, None):
            which = [int(s) - 1 for s in np.atleast_1d(subclass)]
        if which:
            sum_sub = {}
            for s in which:
                ins = sub == s
                rows = []
                for nm, xf in vars_:
                    x = xf()
                    bv = bool(np.all((x == 0) | (x == 1)))
                    std = smd_denom(x, t, sw, sdd, bv) if standardize else None
                    rows.append(_bal1var_subclass(x[ins], t[ins], sw[ins], bv, std, standardize))
                sum_sub[str(s + 1)] = pd.DataFrame(rows, index=[v[0] for v in vars_], columns=names[:6])
    return SummaryMatchIt(sum_all, sum_matched, red, nn, sum_sub, qn, m.method)


def _bal1var_subclass(x, t, sw, bin_var, std, standardize):
    out = np.full(6, np.nan)
    i1, i0 = t == 1, t == 0
    too_small = i1.sum() < 2 and i0.sum() < 2
    out[0] = _wm(x[i1], sw[i1])
    out[1] = _wm(x[i0], sw[i0])
    md = out[0] - out[1]
    if standardize and abs(md) > 1e-8:
        if not too_small:
            out[2] = md / std
    else:
        out[2] = md
    if bin_var:
        out[4] = out[5] = abs(md)
    elif not too_small:
        out[3] = _wvar(x[i1], bin_var, sw[i1]) / _wvar(x[i0], bin_var, sw[i0])
        out[4], out[5] = qqsum(x, t, sw, standardize)
    return out


def _qn(t, sub, discarded):
    levels = np.arange(sub.max() + 1) if (sub >= 0).any() else np.array([], int)
    cols = {}
    for s in levels:
        m = (sub == s) & ~discarded
        cols[str(s + 1)] = [((t == 0) & m).sum(), ((t == 1) & m).sum()]
    um = (sub < 0) & ~discarded
    if um.any():
        cols["Unmatched"] = [((t == 0) & um).sum(), ((t == 1) & um).sum()]
    if discarded.any():
        cols["Discarded"] = [((t == 0) & discarded).sum(), ((t == 1) & discarded).sum()]
    df = pd.DataFrame(cols, index=["Control", "Treated"])
    df.loc["Total"] = df.sum()
    df["All"] = df.sum(axis=1)
    return df
