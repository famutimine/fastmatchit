"""Exact optimal assignment on a line in O(N log N) ("slope trick" min-cost flow).

Rows (each needing `k` partners) and columns (capacity 1) are points on the real line;
cost = sum |x_row - x_col|. This is a min-cost flow on the path through the sorted points;
the convex value function F(flow across a gap) is carried as weighted breakpoints in two
heaps. Backtracking the stored argmins gives the set of columns used; pairing rows and
used columns in sorted order is then optimal (convex cost on a line). Used for optimal
pair / k:1 matching on a propensity score, where it replaces optmatch's dense network.
"""
from __future__ import annotations

import numpy as np
from numba import njit

BIG = 1e30


@njit(cache=True)
def _push(hp, hw, size, p, w):
    # min-heap on hp
    i = size
    hp[i] = p
    hw[i] = w
    while i > 0:
        par = (i - 1) >> 1
        if hp[par] > hp[i]:
            hp[par], hp[i] = hp[i], hp[par]
            hw[par], hw[i] = hw[i], hw[par]
            i = par
        else:
            break
    return size + 1


@njit(cache=True)
def _pop(hp, hw, size):
    p = hp[0]
    w = hw[0]
    size -= 1
    hp[0] = hp[size]
    hw[0] = hw[size]
    i = 0
    while True:
        l = 2 * i + 1
        r = l + 1
        m = i
        if l < size and hp[l] < hp[m]:
            m = l
        if r < size and hp[r] < hp[m]:
            m = r
        if m == i:
            break
        hp[m], hp[i] = hp[i], hp[m]
        hw[m], hw[i] = hw[i], hw[m]
        i = m
    return p, w, size


@njit(cache=True)
def line_assign(z, kind, supply):
    """z: sorted positions; kind[i] = 1 row / 0 column; supply[i] = units for rows.

    Returns (used column mask over points, optimal cost).
    """
    N = z.shape[0]
    cap = 4 * N + 16
    # L stored as min-heap of negated positions (max-heap)
    Lp = np.empty(cap, np.int64)
    Lw = np.empty(cap)
    Rp = np.empty(cap, np.int64)
    Rw = np.empty(cap)
    ls = 0
    rs = 0
    addL = 0
    addR = 0
    minval = 0.0
    ls = _push(Lp, Lw, ls, 0, BIG)
    rs = _push(Rp, Rw, rs, 0, BIG)
    lo = np.zeros(N, np.int64)
    for i in range(N):
        if kind[i] == 1:
            addL += supply[i]
            addR += supply[i]
        else:
            lo[i] = -Lp[0] + addL
            addL -= 1
        if i == N - 1:
            break
        g = z[i + 1] - z[i]
        if g <= 0.0:
            continue
        # + g * max(0, f - 0)
        topL = -Lp[0] + addL
        if 0 >= topL:
            rs = _push(Rp, Rw, rs, 0 - addR, g)
        else:
            ls = _push(Lp, Lw, ls, -(0 - addL), g)
            rem = g
            while rem > 0:
                q, w, ls = _pop(Lp, Lw, ls)
                p = -q + addL
                take = w if w < rem else rem
                rs = _push(Rp, Rw, rs, p - addR, take)
                if w > take:
                    ls = _push(Lp, Lw, ls, q, w - take)
                minval += take * (p - 0)
                rem -= take
        # + g * max(0, 0 - f)
        botR = Rp[0] + addR
        if 0 <= botR:
            ls = _push(Lp, Lw, ls, -(0 - addL), g)
        else:
            rs = _push(Rp, Rw, rs, 0 - addR, g)
            rem = g
            while rem > 0:
                q, w, rs = _pop(Rp, Rw, rs)
                p = q + addR
                take = w if w < rem else rem
                ls = _push(Lp, Lw, ls, -(p - addL), take)
                if w > take:
                    rs = _push(Rp, Rw, rs, q, w - take)
                minval += take * (0 - p)
                rem -= take
        if ls > cap - 4 or rs > cap - 4:
            # grow storage
            nc = cap * 2
            a = np.empty(nc, np.int64)
            a[:ls] = Lp[:ls]
            Lp = a
            b = np.empty(nc)
            b[:ls] = Lw[:ls]
            Lw = b
            c = np.empty(nc, np.int64)
            c[:rs] = Rp[:rs]
            Rp = c
            d = np.empty(nc)
            d[:rs] = Rw[:rs]
            Rw = d
            cap = nc
    # backtrack from zero flow after the last point
    used = np.zeros(N, np.bool_)
    f = 0
    cost = 0.0
    for i in range(N - 1, -1, -1):
        if i < N - 1:
            cost += (z[i + 1] - z[i]) * abs(f)
        if kind[i] == 1:
            f = f - supply[i]
        else:
            if f < lo[i]:
                used[i] = True
                f = f + 1
    return used, cost


def line_pair_match(xr, xc, k=1):
    """Optimal assignment of each row to k distinct columns minimizing sum |xr - xc|.

    Requires len(xc) >= k * len(xr). Returns array (nr, k) of column indices.
    """
    xr = np.asarray(xr, float)
    xc = np.asarray(xc, float)
    nr, nc = len(xr), len(xc)
    z = np.r_[xr, xc]
    kind = np.r_[np.ones(nr, np.int8), np.zeros(nc, np.int8)]
    # rows before columns at equal positions (any order is optimal; this is deterministic)
    order = np.lexsort((1 - kind, z))
    zs = z[order]
    ks = kind[order]
    sup = np.where(ks == 1, k, 0).astype(np.int64)
    used, cost = line_assign(zs, ks, sup)
    used_cols = order[used] - nr
    used_cols = used_cols[np.argsort(xc[used_cols], kind="stable")]
    rord = np.argsort(xr, kind="stable")
    out = -np.ones((nr, k), np.int64)
    out[np.repeat(rord, k), np.tile(np.arange(k), nr)] = used_cols[:nr * k]
    return out
