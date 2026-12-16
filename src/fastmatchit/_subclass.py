"""Propensity score subclassification (method = 'subclass')."""
from __future__ import annotations

import warnings
import numpy as np

from ._weights import weights_from_subclass


def _r_quantile(x, probs):
    return np.quantile(np.asarray(x, float), probs)  # type 7 == numpy 'linear'


def subclass_scoot(sub, treat, x, min_n):
    """Port of MatchIt's subclass_scootC(): move units so every subclass has >= min_n
    units of each treatment group."""
    if min_n == 0:
        return sub
    ok0 = sub >= 0
    if ok0.any():
        # R's subclass_scoot(): nothing to do, or impossible (as R, raise an error)
        us0, s0 = np.unique(sub[ok0], return_inverse=True)
        tab = np.stack([np.bincount(s0[treat[ok0] == g], minlength=len(us0)) for g in (0, 1)])
        if (tab >= min_n).all():
            return sub
        if (tab.sum(axis=1) < len(us0) * min_n).any():
            raise ValueError(f"not enough units to fit {min_n} treated and control unit"
                             f"{'s' if min_n > 1 else ''} in each subclass")
    sub = sub.copy()
    ok = sub >= 0
    s_ = sub[ok]
    t_ = treat[ok]
    x_ = x[ok]
    us = np.unique(s_)
    s_ = np.searchsorted(us, s_)
    nsub = len(us)
    left = False
    _, first = np.unique(t_, return_index=True)
    for t in t_[np.sort(first)]:
        indt = np.nonzero(t_ == t)[0]
        subtab = np.bincount(s_[indt], minlength=nsub).astype(float)
        for _m in range(min_n):
            while subtab.min() <= 0:
                zs = np.nonzero(subtab == 0)[0]
                if not len(zs):
                    break
                s = int(zs[0])
                if s == nsub - 1:
                    left = True
                elif s == 0:
                    left = False
                else:
                    score = 0.0
                    for s2 in range(nsub):
                        if subtab[s2] <= 1 or s2 == s:
                            continue
                        score += (subtab[s2] - 1) / (s2 - s)
                    left = score <= 0
                if left:
                    s2 = s - 1
                    while s2 >= 0 and subtab[s2] <= 0:
                        s2 -= 1
                else:
                    s2 = s + 1
                    while s2 < nsub and subtab[s2] <= 0:
                        s2 += 1
                cand = indt[s_[indt] == s2]
                best_i = cand[0]
                best_x = x_[best_i]
                for i in cand[1:]:
                    if left:
                        if x_[i] < best_x:
                            continue
                    else:
                        if x_[i] > best_x:
                            continue
                    best_i, best_x = i, x_[i]
                s_[best_i] = s
                subtab[s] += 1
                subtab[s2] -= 1
            subtab -= 1
    sub[ok] = us[s_]
    return sub


def matchit2subclass(ctx):
    est = ctx.estimand
    kw = ctx.kwargs
    subclass = kw.get("subclass", 6)
    min_n = int(kw.get("min_n", 1))
    if np.isscalar(subclass) and float(subclass).is_integer() and subclass > 1:
        sprobs = np.linspace(0, 1, int(subclass) + 1)
        nsub = int(subclass)
    else:
        arr = np.asarray(subclass, float)
        if np.all((arr >= 0) & (arr <= 1)) and not np.all((arr == 0) | (arr == 1)):
            sprobs = np.unique(np.r_[0, 1, arr])
            nsub = len(sprobs) - 1
        else:
            raise ValueError("`subclass` must be the number of subclasses (> 1) or a vector of quantiles")
    d = ctx.distance
    if d is None:
        raise ValueError("method = 'subclass' requires a propensity score distance")
    t = ctx.treat
    disc = ctx.discarded
    if est == "ATT":
        qu = _r_quantile(d[t == 1], sprobs)
    elif est == "ATC":
        qu = _r_quantile(d[t == 0], sprobs)
    else:
        qu = _r_quantile(d, sprobs)
    sub = -np.ones(len(t), np.int64)
    # findInterval(all.inside = TRUE): 1..length(qu)-1
    iv = np.searchsorted(qu, d[~disc], side="right")
    iv = np.clip(iv, 1, len(qu) - 1)
    sub[~disc] = iv - 1
    if len(np.unique(sub[sub >= 0])) != nsub:
        warnings.warn("Not all subclasses were filled; consider fewer subclasses", UserWarning)
    if min_n == 0:
        ok_sub = np.intersect1d(sub[~disc & (t == 1)], sub[~disc & (t == 0)])
        bad = ~disc & ~np.isin(sub, ok_sub)
        sub[bad] = -1
    else:
        sub[~disc] = subclass_scoot(sub[~disc], t[~disc], d[~disc], min_n)
    from ._optimal import _relabel
    sub = _relabel(sub)
    w = weights_from_subclass(sub, t, est, ctx.s_weights)
    return dict(subclass=sub, weights=w, q_cut=qu)
