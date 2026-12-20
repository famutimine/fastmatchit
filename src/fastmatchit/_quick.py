# SPDX-License-Identifier: GPL-3.0-or-later
# Translates quickmatch and scclust (GPL (>= 3)); see docs/PROVENANCE.md.
"""Generalized full matching (method = 'quick'): port of quickmatch / scclust.

Savje, Higgins & Sekhon (2021). Every unit points to its nearest unit of the other
treatment group (a nearest-neighbour digraph); seeds with disjoint neighbourhoods are
chosen with scclust's "inwards updating" rule (bucket-sorted by in-degree, updated as
seeds are picked); each seed plus its neighbour forms a subclass; remaining units join
the subclass of their nearest seed. O(n log n) overall.
"""
from __future__ import annotations

from ._threads import workers as _workers
import numpy as np
from numba import njit
from scipy.spatial import cKDTree

from ._weights import weights_from_subclass


@njit(cache=True)
def _decrease(v, cnt, vidx, bidx, sorted_v, cur):
    move_from = vidx[v]
    move_to = bidx[cnt[v]]
    if move_to <= cur:
        move_to = cur + 1
        bidx[cnt[v] - 1] = move_to
    bidx[cnt[v]] = move_to + 1
    cnt[v] -= 1
    w = sorted_v[move_to]
    sorted_v[move_from] = w
    sorted_v[move_to] = v
    vidx[sorted_v[move_to]] = move_to
    vidx[sorted_v[move_from]] = move_from


@njit(cache=True)
def find_seeds_inwards_updating(tail_ptr, head, n):
    cnt = np.zeros(n, np.int64)
    for a in range(head.shape[0]):
        cnt[head[a]] += 1
    maxin = 0
    for v in range(n):
        if cnt[v] > maxin:
            maxin = cnt[v]
    bcount = np.zeros(maxin + 1, np.int64)
    for v in range(n):
        bcount[cnt[v]] += 1
    bidx = np.empty(maxin + 2, np.int64)
    bidx[0] = bcount[0]
    for b in range(1, maxin + 1):
        bidx[b] = bidx[b - 1] + bcount[b]
    sorted_v = np.empty(n, np.int64)
    vidx = np.empty(n, np.int64)
    for v in range(n - 1, -1, -1):
        bidx[cnt[v]] -= 1
        sorted_v[bidx[cnt[v]]] = v
        vidx[v] = bidx[cnt[v]]
    marks = np.zeros(n, np.bool_)
    seeds = np.empty(n, np.int64)
    ns = 0
    for cur in range(n):
        v = sorted_v[cur]
        ok = not marks[v] and tail_ptr[v + 1] > tail_ptr[v]
        if ok:
            for a in range(tail_ptr[v], tail_ptr[v + 1]):
                if marks[head[a]]:
                    ok = False
                    break
        if ok:
            seeds[ns] = v
            ns += 1
            for a in range(tail_ptr[v], tail_ptr[v + 1]):
                marks[head[a]] = True
            marks[v] = True
            for a in range(tail_ptr[v], tail_ptr[v + 1]):
                w = head[a]
                if cur < vidx[w]:
                    for b in range(tail_ptr[w], tail_ptr[w + 1]):
                        x = head[b]
                        if (not marks[x]) and cur < vidx[x] and tail_ptr[x + 1] > tail_ptr[x]:
                            _decrease(x, cnt, vidx, bidx, sorted_v, cur)
        elif not marks[v]:
            for a in range(tail_ptr[v], tail_ptr[v + 1]):
                x = head[a]
                if (not marks[x]) and cur < vidx[x] and tail_ptr[x + 1] > tail_ptr[x]:
                    _decrease(x, cnt, vidx, bidx, sorted_v, cur)
    return seeds[:ns]


def _nearest_in(Q, T, ids_T):
    """Nearest point of T (indices ids_T) for each row of Q."""
    if T.shape[0] == 0:
        return np.full(Q.shape[0], np.inf), -np.ones(Q.shape[0], np.int64)
    if T.shape[1] == 1:
        t = T[:, 0]
        o = np.argsort(t, kind="stable")
        ts = t[o]
        q = Q[:, 0]
        p = np.searchsorted(ts, q)
        pl = np.clip(p - 1, 0, len(ts) - 1)
        pr = np.clip(p, 0, len(ts) - 1)
        dl = np.abs(q - ts[pl])
        dr = np.abs(ts[pr] - q)
        use_r = dr < dl
        idx = np.where(use_r, pr, pl)
        return np.minimum(dl, dr), ids_T[o[idx]]
    d, i = cKDTree(T).query(Q, k=1, workers=_workers())
    return d, ids_T[i]


def quickmatch(X, treat, caliper=None):
    """Return subclass labels (-1 = unassigned) for generalized full matching."""
    X = np.asarray(X, float)
    if X.ndim == 1:
        X = X[:, None]
    treat = np.asarray(treat)
    n = len(treat)
    i1 = np.nonzero(treat == 1)[0]
    i0 = np.nonzero(treat == 0)[0]
    if len(i1) == 0 or len(i0) == 0:
        return -np.ones(n, np.int64)
    nn_d = np.empty(n)
    nn_i = np.empty(n, np.int64)
    nn_d[i1], nn_i[i1] = _nearest_in(X[i1], X[i0], i0)
    nn_d[i0], nn_i[i0] = _nearest_in(X[i0], X[i1], i1)
    radius = np.inf if caliper is None else caliper / 2.0
    has = nn_d <= radius
    tail_ptr = np.zeros(n + 1, np.int64)
    tail_ptr[1:] = np.cumsum(has)
    head = nn_i[has].astype(np.int64)
    seeds = find_seeds_inwards_updating(tail_ptr, head, n)
    lab = -np.ones(n, np.int64)
    lab[seeds] = np.arange(len(seeds))
    lab[nn_i[seeds]] = np.arange(len(seeds))
    un = np.nonzero(lab < 0)[0]
    if len(un) and len(seeds):
        d, s = _nearest_in(X[un], X[seeds], seeds)
        ok = d <= radius
        lab[un[ok]] = lab[s[ok]]
    return lab


def matchit2quick(ctx):
    est = ctx.estimand
    if est not in ("ATT", "ATC", "ATE"):
        raise ValueError("estimand must be 'ATT', 'ATC' or 'ATE' for method = 'quick'")
    treat = ctx.treat
    keep = ~ctx.discarded
    n = len(treat)
    if ctx.mahcovs is not None:
        X = ctx.mahcovs
    else:
        if ctx.distance is None:
            raise ValueError("method = 'quick' requires a distance")
        X = np.asarray(ctx.distance, float)[:, None]
    cal = None
    if ctx.caliper:
        if ctx.mahcovs is not None and not ctx.is_full_mahalanobis:
            raise ValueError("with method = 'quick', a caliper can only be used when distance is a "
                             "propensity score or vector and mahvars is not specified")
        if set(ctx.caliper) != {""}:
            raise ValueError("with method = 'quick', calipers cannot be placed on covariates")
        cal = ctx.caliper[""]
    ex = ctx.exact if ctx.exact is not None else np.zeros(n, np.int64)
    sub = -np.ones(n, np.int64)
    nxt = 0
    for s in np.unique(ex[keep]):
        idx = np.nonzero(keep & (ex == s))[0]
        tt = treat[idx]
        if tt.min() == tt.max():
            continue
        lab = quickmatch(X[idx], tt, caliper=cal)
        ok = lab >= 0
        if ok.any():
            sub[idx[ok]] = nxt + lab[ok]
            nxt += lab[ok].max() + 1
    if (sub < 0).all():
        raise ValueError("No matches were found")
    from ._optimal import _relabel
    sub = _relabel(sub)
    w = weights_from_subclass(sub, treat, est, ctx.s_weights)
    return dict(subclass=sub, weights=w)
