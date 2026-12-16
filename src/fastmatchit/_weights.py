"""Matching weights from subclasses / match matrices (MatchIt semantics)."""
from __future__ import annotations

import numpy as np
from numba import njit


def weights_from_subclass(subclass, treat, estimand="ATT", s_weights=None):
    """subclass: int array with -1 for unmatched."""
    treat = np.asarray(treat)
    sub = np.asarray(subclass)
    n = len(treat)
    sw = np.ones(n) if s_weights is None else np.asarray(s_weights, float)
    ok = sub >= 0
    i1 = (treat == 1) & ok
    i0 = (treat == 0) & ok
    if sw[i1].sum() == 0:
        if sw[i0].sum() == 0:
            raise ValueError("no units were matched")
        raise ValueError("no treated units were matched")
    if sw[i0].sum() == 0:
        raise ValueError("no control units were matched")
    ns = int(sub.max()) + 1
    mass1 = np.bincount(sub[i1], weights=sw[i1], minlength=ns)
    mass0 = np.bincount(sub[i0], weights=sw[i0], minlength=ns)
    w = np.zeros(n)
    with np.errstate(divide="ignore", invalid="ignore"):
        if estimand == "ATT":
            w[i1] = 1.0
            w[i0] = (mass1 / mass0)[sub[i0]]
        elif estimand == "ATC":
            w[i1] = (mass0 / mass1)[sub[i1]]
            w[i0] = 1.0
        elif estimand == "ATE":
            w[i1] = 1 + (mass0 / mass1)[sub[i1]]
            w[i0] = 1 + (mass1 / mass0)[sub[i0]]
        else:
            raise ValueError(estimand)
    w[~np.isfinite(w)] = 0.0
    return w


@njit(cache=True)
def _weights_mm(mm, focal_idx, treat, n):
    w = np.zeros(n)
    for r in range(mm.shape[0]):
        k = 0
        for j in range(mm.shape[1]):
            if mm[r, j] >= 0:
                k += 1
        if k == 0:
            continue
        for j in range(mm.shape[1]):
            c = mm[r, j]
            if c >= 0:
                w[c] += 1.0 / k
        w[focal_idx[r]] += 1.0
    return w


def weights_from_mm(mm, focal_idx, treat):
    w = _weights_mm(np.asarray(mm, np.int64), np.asarray(focal_idx, np.int64),
                    np.asarray(treat), len(treat))
    if np.all(w == 0):
        raise ValueError("no units were matched")
    return w


def subclass_from_mm(mm, focal_idx, n):
    """Subclass per unit for matching without replacement (numbered by focal row order)."""
    sub = -np.ones(n, np.int64)
    has = (mm >= 0).any(axis=1)
    rows = np.nonzero(has)[0]
    lab = np.arange(len(rows))
    sub[np.asarray(focal_idx)[rows]] = lab
    mmr = mm[rows]
    rr = np.repeat(lab, mmr.shape[1])
    flat = mmr.ravel()
    ok = flat >= 0
    sub[flat[ok]] = rr[ok]
    return sub


def mm_from_subclass(subclass, treat, focal=1):
    """Match matrix (rows: focal units in data order) from subclasses."""
    treat = np.asarray(treat)
    sub = np.asarray(subclass)
    focal_idx = np.nonzero(treat == focal)[0]
    other = np.nonzero((treat != focal) & (sub >= 0))[0]
    if len(other) == 0:
        return -np.ones((len(focal_idx), 1), np.int64), focal_idx
    order = np.argsort(sub[other], kind="stable")
    other = other[order]
    so = sub[other]
    ns = int(sub.max()) + 1 if (sub >= 0).any() else 0
    starts = np.searchsorted(so, np.arange(ns + 1))
    counts = np.diff(starts)
    fs = sub[focal_idx]
    maxk = int(counts[fs[fs >= 0]].max()) if (fs >= 0).any() else 1
    mm = -np.ones((len(focal_idx), max(maxk, 1)), np.int64)
    for r, s in enumerate(fs):
        if s < 0:
            continue
        mem = other[starts[s]:starts[s + 1]]
        mm[r, :len(mem)] = mem
    return mm, focal_idx


def make_sum_to_n(w, by):
    w = np.asarray(w, float).copy()
    pos = w > 0
    for g in np.unique(by[pos]):
        m = pos & (by == g)
        w[m] = m.sum() * w[m] / w[m].sum()
    return w
