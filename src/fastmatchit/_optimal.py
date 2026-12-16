"""Optimal pair matching and optimal full matching.

R's MatchIt delegates these to optmatch (min-cost network flow on a dense distance
matrix: O(n^2) memory). Here problems are solved on a *sparse* candidate graph
(k nearest neighbours) and then certified globally optimal with LP duality: every
edge left out of the graph is checked (locally, via sorted scans or KD-tree ball
queries) for negative reduced cost; violators are added and the problem re-solved.
The result is the exact optimum of the full problem, at near-linear cost.

* pair / fixed-ratio matching  -> rectangular assignment (rows = focal units x ratio)
* unconstrained full matching   -> minimum-weight edge cover, reduced to assignment
* constrained full matching / variable-ratio optimal -> optmatch's min-cost flow network,
  solved with HiGHS (scipy.optimize.linprog) on the sparse graph, same certification.
"""
from __future__ import annotations

import warnings
import numpy as np
from numba import njit
from scipy import sparse
from scipy.sparse.csgraph import connected_components

from ._lap import solve_assignment
from ._nn_kernels import _constraints_ok
from ._weights import weights_from_subclass, mm_from_subclass

TOL = 1e-9


# ============================================================================ distance oracle

class Oracle:
    """Distances/constraints between row units and column units of one subproblem."""

    def __init__(self, rows, cols, x=None, Z=None, Dm=None, frow=None, ccol=None,
                 A=None, C=None, cw=None, ps=None, ps_cal=None, dm_cal=None):
        self.rows = np.asarray(rows, np.int64)
        self.cols = np.asarray(cols, np.int64)
        self.x, self.Z, self.Dm = x, Z, Dm
        self.frow, self.ccol = frow, ccol
        n = len(x) if x is not None else (len(Z) if Z is not None else len(frow))
        self.A = np.zeros((n, 0), np.int64) if A is None else A
        self.C = np.zeros((n, 0)) if C is None else C
        self.cw = np.zeros(0) if cw is None else cw
        self.has_ps_cal = ps_cal is not None
        self.ps = np.zeros(n) if ps is None else ps
        self.ps_cal = 0.0 if ps_cal is None else float(ps_cal)
        self.dm_cal = dm_cal
        self.kind = "dense" if Dm is not None else ("1d" if Z is None else "md")

    def dist(self, ri, cj):
        """Distances for arrays of local row / col indices."""
        if self.kind == "1d":
            return np.abs(self.x[self.rows[ri]] - self.x[self.cols[cj]])
        if self.kind == "md":
            return np.sqrt(((self.Z[self.rows[ri]] - self.Z[self.cols[cj]]) ** 2).sum(1))
        return self.Dm[self.frow[self.rows[ri]], self.ccol[self.cols[cj]]]

    def allowed(self, ri, cj):
        ok = np.ones(len(ri), bool)
        if self.A.shape[1] or self.cw.shape[0] or self.has_ps_cal:
            ok = _allowed_vec(self.rows[ri], self.cols[cj], self.A, self.C, self.cw,
                              self.has_ps_cal, self.ps, self.ps_cal)
        if self.kind == "dense":
            d = self.dist(ri, cj)
            ok &= np.isfinite(d)
            if self.dm_cal is not None:
                ok &= (d <= self.dm_cal) if self.dm_cal >= 0 else (d >= -self.dm_cal)
        return ok


@njit(cache=True)
def _allowed_vec(ru, cu, A, C, cw, has_ps_cal, ps, ps_cal):
    out = np.empty(ru.shape[0], np.bool_)
    for k in range(ru.shape[0]):
        out[k] = _constraints_ok(ru[k], cu[k], A, C, cw, has_ps_cal, ps, ps_cal)
    return out


# ---------------------------------------------------------------- 1-D candidate edges / scans

@njit(cache=True)
def _knn_1d(qx, q_units, tx, t_units, t_order, K, A, C, cw, has_ps_cal, ps, ps_cal,
            max_scan, q_is_row):
    """For each query unit, up to K nearest allowed targets (1-D)."""
    nq = qx.shape[0]
    nt = tx.shape[0]
    out_q = np.empty(nq * K, np.int64)
    out_t = np.empty(nq * K, np.int64)
    cnt = 0
    for a in range(nq):
        x = qx[a]
        lo = 0
        hi = nt
        while lo < hi:
            mid = (lo + hi) >> 1
            if tx[t_order[mid]] < x:
                lo = mid + 1
            else:
                hi = mid
        l = lo - 1
        r = lo
        found = 0
        steps = 0
        while found < K and (l >= 0 or r < nt) and steps < max_scan:
            dl = x - tx[t_order[l]] if l >= 0 else np.inf
            dr = tx[t_order[r]] - x if r < nt else np.inf
            if dl <= dr:
                b = t_order[l]
                l -= 1
            else:
                b = t_order[r]
                r += 1
            steps += 1
            if q_is_row:
                ok = _constraints_ok(q_units[a], t_units[b], A, C, cw, has_ps_cal, ps, ps_cal)
            else:
                ok = _constraints_ok(t_units[b], q_units[a], A, C, cw, has_ps_cal, ps, ps_cal)
            if not ok:
                continue
            out_q[cnt] = a
            out_t[cnt] = b
            cnt += 1
            found += 1
    return out_q[:cnt], out_t[:cnt]


@njit(cache=True)
def _scan_1d(qx, q_units, qalpha, qrad, tx, t_units, t_order, tbeta, A, C, cw,
             has_ps_cal, ps, ps_cal, q_is_row, tol, max_per):
    """Pairs (q, t) with |dx| < qrad[q] and |dx| + qalpha[q] + tbeta[t] < -tol (allowed).

    Scans outward (closest first) and keeps at most `max_per` violators per query, so each
    certification round adds O(n) edges; repeated rounds converge to the exact optimum.
    """
    nq = qx.shape[0]
    nt = tx.shape[0]
    cap = 1024
    out_q = np.empty(cap, np.int64)
    out_t = np.empty(cap, np.int64)
    cnt = 0
    for a in range(nq):
        rad = qrad[a]
        if not (rad > 0):
            continue
        x = qx[a]
        lo = 0
        hi = nt
        while lo < hi:
            mid = (lo + hi) >> 1
            if tx[t_order[mid]] < x:
                lo = mid + 1
            else:
                hi = mid
        l = lo - 1
        r = lo
        found = 0
        while found < max_per:
            dl = x - tx[t_order[l]] if l >= 0 else np.inf
            dr = tx[t_order[r]] - x if r < nt else np.inf
            if dl <= dr:
                if dl >= rad:
                    break
                b = t_order[l]
                d = dl
                l -= 1
            else:
                if dr >= rad:
                    break
                b = t_order[r]
                d = dr
                r += 1
            if d + qalpha[a] + tbeta[b] < -tol:
                if q_is_row:
                    ok = _constraints_ok(q_units[a], t_units[b], A, C, cw, has_ps_cal, ps, ps_cal)
                else:
                    ok = _constraints_ok(t_units[b], q_units[a], A, C, cw, has_ps_cal, ps, ps_cal)
                if ok:
                    if cnt == cap:
                        cap *= 2
                        nq_ = np.empty(cap, np.int64)
                        nt_ = np.empty(cap, np.int64)
                        nq_[:cnt] = out_q[:cnt]
                        nt_[:cnt] = out_t[:cnt]
                        out_q = nq_
                        out_t = nt_
                    out_q[cnt] = a
                    out_t[cnt] = b
                    cnt += 1
                    found += 1
    return out_q[:cnt], out_t[:cnt]


@njit(cache=True)
def _nearest_allowed_1d(qx, q_units, tx, t_units, t_order, A, C, cw, has_ps_cal, ps, ps_cal,
                        q_is_row):
    """Distance to (and index of) the nearest allowed target for each query."""
    nq = qx.shape[0]
    nt = tx.shape[0]
    md = np.full(nq, np.inf)
    arg = -np.ones(nq, np.int64)
    for a in range(nq):
        x = qx[a]
        lo = 0
        hi = nt
        while lo < hi:
            mid = (lo + hi) >> 1
            if tx[t_order[mid]] < x:
                lo = mid + 1
            else:
                hi = mid
        l = lo - 1
        r = lo
        while l >= 0 or r < nt:
            dl = x - tx[t_order[l]] if l >= 0 else np.inf
            dr = tx[t_order[r]] - x if r < nt else np.inf
            if dl <= dr:
                b = t_order[l]
                l -= 1
                d = dl
            else:
                b = t_order[r]
                r += 1
                d = dr
            if q_is_row:
                ok = _constraints_ok(q_units[a], t_units[b], A, C, cw, has_ps_cal, ps, ps_cal)
            else:
                ok = _constraints_ok(t_units[b], q_units[a], A, C, cw, has_ps_cal, ps, ps_cal)
            if ok:
                md[a] = d
                arg[a] = b
                break
    return md, arg


# ---------------------------------------------------------------- generic (1-D / multivariate / dense)

def _knn(o: Oracle, K, from_rows=True):
    """Candidate edges (local row idx, local col idx): K nearest allowed per query side."""
    nr, nc = len(o.rows), len(o.cols)
    if o.kind == "dense":
        r, c = np.meshgrid(np.arange(nr), np.arange(nc), indexing="ij")
        r, c = r.ravel(), c.ravel()
        ok = o.allowed(r, c)
        return r[ok], c[ok]
    if o.kind == "1d":
        xr = o.x[o.rows]
        xc = o.x[o.cols]
        if from_rows:
            order = np.argsort(xc, kind="stable")
            q, t = _knn_1d(xr, o.rows, xc, o.cols, order, K, o.A, o.C, o.cw, o.has_ps_cal,
                           o.ps, o.ps_cal, 50 * K + 1000, True)
            return q, t
        order = np.argsort(xr, kind="stable")
        q, t = _knn_1d(xc, o.cols, xr, o.rows, order, K, o.A, o.C, o.cw, o.has_ps_cal,
                       o.ps, o.ps_cal, 50 * K + 1000, False)
        return t, q
    # multivariate: KD-tree
    from scipy.spatial import cKDTree
    Zr, Zc = o.Z[o.rows], o.Z[o.cols]
    if from_rows:
        tree, Q, nt = cKDTree(Zc), Zr, nc
    else:
        tree, Q, nt = cKDTree(Zr), Zc, nr
    kk = min(nt, K if not (o.A.shape[1] or o.cw.shape[0] or o.has_ps_cal) else 4 * K)
    _, idx = tree.query(Q, k=kk, workers=-1)
    idx = np.asarray(idx).reshape(len(Q), -1)
    q = np.repeat(np.arange(len(Q)), idx.shape[1])
    t = idx.ravel()
    good = t < nt
    q, t = q[good], t[good]
    if from_rows:
        ok = o.allowed(q, t)
        return q[ok], t[ok]
    ok = o.allowed(t, q)
    return t[ok], q[ok]


def _nearest_allowed(o: Oracle, of_rows=True):
    """(dist, local index) of nearest allowed partner for each row (or col) unit."""
    nr, nc = len(o.rows), len(o.cols)
    if o.kind == "1d":
        if of_rows:
            order = np.argsort(o.x[o.cols], kind="stable")
            return _nearest_allowed_1d(o.x[o.rows], o.rows, o.x[o.cols], o.cols, order, o.A, o.C,
                                       o.cw, o.has_ps_cal, o.ps, o.ps_cal, True)
        order = np.argsort(o.x[o.rows], kind="stable")
        return _nearest_allowed_1d(o.x[o.cols], o.cols, o.x[o.rows], o.rows, order, o.A, o.C,
                                   o.cw, o.has_ps_cal, o.ps, o.ps_cal, False)
    if o.kind == "dense":
        r, c = np.meshgrid(np.arange(nr), np.arange(nc), indexing="ij")
        D = o.Dm[np.ix_(o.frow[o.rows], o.ccol[o.cols])].astype(float).copy()
        ok = o.allowed(r.ravel(), c.ravel()).reshape(nr, nc)
        D[~ok] = np.inf
        if of_rows:
            return D.min(1), np.where(np.isfinite(D.min(1)), D.argmin(1), -1)
        return D.min(0), np.where(np.isfinite(D.min(0)), D.argmin(0), -1)
    # multivariate
    from scipy.spatial import cKDTree
    Zr, Zc = o.Z[o.rows], o.Z[o.cols]
    Q, T = (Zr, Zc) if of_rows else (Zc, Zr)
    nt = len(T)
    tree = cKDTree(T)
    constrained = o.A.shape[1] or o.cw.shape[0] or o.has_ps_cal
    md = np.full(len(Q), np.inf)
    arg = -np.ones(len(Q), np.int64)
    k = 1 if not constrained else min(nt, 16)
    todo = np.arange(len(Q))
    while len(todo):
        dd, ii = tree.query(Q[todo], k=k, workers=-1)
        dd = np.asarray(dd).reshape(len(todo), -1)
        ii = np.asarray(ii).reshape(len(todo), -1)
        nxt = []
        for a_pos, a in enumerate(todo):
            for d, j in zip(dd[a_pos], ii[a_pos]):
                if j >= nt:
                    break
                okk = o.allowed(np.array([a]), np.array([j])) if of_rows else o.allowed(np.array([j]), np.array([a]))
                if okk[0]:
                    md[a], arg[a] = d, j
                    break
            else:
                if k < nt:
                    nxt.append(a)
        todo = np.asarray(nxt, np.int64)
        k = min(nt, k * 4)
    return md, arg


@njit(cache=True)
def _argmin_violations_1d(qx, alpha, tx_sorted, tidx_sorted, beta_sorted, tol):
    """For each query, the most violating target on each side (1-D, unconstrained):
    rc = |x_q - x_t| + alpha_q + beta_t. Uses prefix/suffix minima: O((n+m) log m)."""
    m = tx_sorted.shape[0]
    suf = np.empty(m + 1)
    sufa = -np.ones(m + 1, np.int64)
    suf[m] = np.inf
    for j in range(m - 1, -1, -1):
        val = tx_sorted[j] + beta_sorted[j]
        if val < suf[j + 1]:
            suf[j] = val
            sufa[j] = j
        else:
            suf[j] = suf[j + 1]
            sufa[j] = sufa[j + 1]
    pre = np.empty(m + 1)
    prea = -np.ones(m + 1, np.int64)
    pre[0] = np.inf
    for j in range(m):
        val = -tx_sorted[j] + beta_sorted[j]
        if val < pre[j]:
            pre[j + 1] = val
            prea[j + 1] = j
        else:
            pre[j + 1] = pre[j]
            prea[j + 1] = prea[j]
    nq = qx.shape[0]
    oq = np.empty(2 * nq, np.int64)
    ot = np.empty(2 * nq, np.int64)
    cnt = 0
    for a in range(nq):
        x = qx[a]
        lo = 0
        hi = m
        while lo < hi:
            mid = (lo + hi) >> 1
            if tx_sorted[mid] < x:
                lo = mid + 1
            else:
                hi = mid
        if suf[lo] - x + alpha[a] < -tol:
            oq[cnt] = a
            ot[cnt] = tidx_sorted[sufa[lo]]
            cnt += 1
        if pre[lo] + x + alpha[a] < -tol:
            oq[cnt] = a
            ot[cnt] = tidx_sorted[prea[lo]]
            cnt += 1
    return oq[:cnt], ot[:cnt]


def _violations(o: Oracle, alpha, beta, row_rad, col_rad, tol=TOL, max_per=16):
    """Allowed pairs with d + alpha[r] + beta[c] < -tol, searched within radii."""
    nr, nc = len(o.rows), len(o.cols)
    alpha = np.asarray(alpha, float)
    beta = np.asarray(beta, float)
    unconstrained = not (o.A.shape[1] or o.cw.shape[0] or o.has_ps_cal)
    if o.kind == "1d" and unconstrained:
        # O(log n) test per unit; only units with a violation get the (capped) outward scan
        xr, xc = o.x[o.rows], o.x[o.cols]
        if row_rad is not None:
            oc = np.argsort(xc, kind="stable")
            q, _ = _argmin_violations_1d(xr, alpha, xc[oc], oc.astype(np.int64), beta[oc], tol)
            rr = np.asarray(row_rad, float).copy()
            mask = np.zeros(nr, bool)
            mask[q] = True
            rr[~mask] = 0.0
            row_rad = rr
        if col_rad is not None:
            orr = np.argsort(xr, kind="stable")
            q, _ = _argmin_violations_1d(xc, beta, xr[orr], orr.astype(np.int64), alpha[orr], tol)
            cr = np.asarray(col_rad, float).copy()
            mask = np.zeros(nc, bool)
            mask[q] = True
            cr[~mask] = 0.0
            col_rad = cr
    if o.kind == "dense":
        r, c = np.meshgrid(np.arange(nr), np.arange(nc), indexing="ij")
        r, c = r.ravel(), c.ravel()
        d = o.dist(r, c)
        bad = (d + alpha[r] + beta[c] < -tol) & np.isfinite(d)
        r, c = r[bad], c[bad]
        ok = o.allowed(r, c)
        return r[ok], c[ok]
    out_r, out_c = [], []
    if o.kind == "1d":
        xr, xc = o.x[o.rows], o.x[o.cols]
        if row_rad is not None:
            oc = np.argsort(xc, kind="stable")
            q, t = _scan_1d(xr, o.rows, alpha, np.asarray(row_rad, float), xc, o.cols, oc, beta,
                            o.A, o.C, o.cw, o.has_ps_cal, o.ps, o.ps_cal, True, tol, max_per)
            out_r.append(q)
            out_c.append(t)
        if col_rad is not None:
            orr = np.argsort(xr, kind="stable")
            q, t = _scan_1d(xc, o.cols, beta, np.asarray(col_rad, float), xr, o.rows, orr, alpha,
                            o.A, o.C, o.cw, o.has_ps_cal, o.ps, o.ps_cal, False, tol, max_per)
            out_r.append(t)
            out_c.append(q)
    else:
        from scipy.spatial import cKDTree
        Zr, Zc = o.Z[o.rows], o.Z[o.cols]
        for side in ("row", "col"):
            rad = row_rad if side == "row" else col_rad
            if rad is None:
                continue
            rad = np.asarray(rad, float)
            sel = np.nonzero(rad > 0)[0]
            if not len(sel):
                continue
            Q, T = (Zr, Zc) if side == "row" else (Zc, Zr)
            tree = cKDTree(T)
            nb = tree.query_ball_point(Q[sel], r=np.minimum(rad[sel], 1e300), workers=-1,
                                       return_sorted=False)
            lens = np.fromiter((len(v) for v in nb), np.int64, len(nb))
            if lens.sum() == 0:
                continue
            q = np.repeat(sel, lens)
            t = np.concatenate([np.asarray(v, np.int64) for v in nb if len(v)])
            rr, cc = (q, t) if side == "row" else (t, q)
            d = o.dist(rr, cc)
            bad = d + alpha[rr] + beta[cc] < -tol
            rr, cc = rr[bad], cc[bad]
            ok = o.allowed(rr, cc)
            out_r.append(rr[ok])
            out_c.append(cc[ok])
    if not out_r:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    return np.concatenate(out_r), np.concatenate(out_c)


def _union_edges(r1, c1, r2, c2, nc):
    key = np.unique(np.r_[np.asarray(r1, np.int64) * nc + c1, np.asarray(r2, np.int64) * nc + c2])
    return key // nc, key % nc


def _grow(er, ec, vr, vc, nc):
    """Add violating edges; returns (er, ec, grew)."""
    n0 = len(er)
    er2, ec2 = _union_edges(er, ec, vr, vc, nc)
    return er2, ec2, len(er2) > n0


# ============================================================================ pair matching

def _greedy_seed(o: Oracle, ratio):
    """Edges of a greedy nearest-neighbour match: guarantees a feasible sparse graph."""
    from ._nearest import nn_match
    nr, nc = len(o.rows), len(o.cols)
    units = np.r_[o.rows, o.cols]
    t_loc = np.r_[np.ones(nr, np.int8), np.zeros(nc, np.int8)]
    A = o.A[units] if o.A.shape[1] else None
    if o.kind == "1d":
        mm, _ = nn_match(t_loc, np.ones(nr + nc, bool), np.full(nr, ratio, np.int64), 1, "largest",
                         distance=o.x[units], antiexact=A)
    else:
        mm, _ = nn_match(t_loc, np.ones(nr + nc, bool), np.full(nr, ratio, np.int64), 1, "data",
                         mahcovs=o.Z[units], antiexact=A)
    rr = np.repeat(np.arange(nr), mm.shape[1])
    cc = mm.ravel()
    ok = cc >= 0
    return rr[ok], cc[ok] - nr


def pair_match(o: Oracle, ratio, K0=None, max_iter=100):
    """Optimal fixed-ratio matching: each row gets exactly `ratio` columns (if feasible).

    Returns col assignment array of shape (nr, ratio) with local col indices (-1 if none).
    """
    nr, nc = len(o.rows), len(o.cols)
    unconstrained = not (o.A.shape[1] or o.cw.shape[0] or o.has_ps_cal)
    if o.kind == "1d" and unconstrained and nc >= ratio * nr:
        from ._line import line_pair_match
        return line_pair_match(o.x[o.rows], o.x[o.cols], ratio), np.zeros(0, np.int64)
    K = K0 or max(8, 4 * ratio + 4)
    er, ec = _knn(o, K)
    if o.kind != "dense":
        er2, ec2 = _knn(o, max(2, ratio + 1), from_rows=False)
        er, ec = _union_edges(er, ec, er2, ec2, nc)
        gr, gc = _greedy_seed(o, ratio)
        er, ec = _union_edges(er, ec, gr, gc, nc)
    for _ in range(max_iter):
        R = nr * ratio
        rows = np.repeat(np.arange(nr), 0)
        # replicate each row `ratio` times: copy k of row i -> i * ratio + k
        rr = (er[:, None] * ratio + np.arange(ratio)[None, :]).ravel()
        cc = np.repeat(ec, ratio)
        cost = np.repeat(o.dist(er, ec), ratio)
        col4row, row4col, u, v, failed = solve_assignment(R, nc, rr, cc, cost)
        if len(failed) and o.kind != "dense" and K < nc:
            K = min(nc, K * 4)
            er2, ec2 = _knn(o, K)
            er, ec = _union_edges(er, ec, er2, ec2, nc)
            continue
        # certify: d - u - v >= 0 on all allowed pairs. Row copies: use min u over copies
        if o.kind == "dense":
            break
        urow = u.reshape(nr, ratio).max(1)  # violation for any copy -> d < max_u + v
        assigned = col4row.reshape(nr, ratio)
        vr, vc = _violations(o, -urow, -v, row_rad=np.maximum(urow, 0), col_rad=None)
        if not len(vr):
            break
        er, ec, grew = _grow(er, ec, vr, vc, nc)
        if not grew:
            break
    return col4row.reshape(nr, ratio), failed


# ============================================================================ full matching

def full_match_unconstrained(o: Oracle, K0=None, max_iter=50):
    """Optimal full matching with no ratio constraints = min-weight edge cover (stars).

    Returns subclass labels for (rows, cols) local units (-1 = unmatched).
    """
    nr, nc = len(o.rows), len(o.cols)
    if K0 is None:
        # On a line few candidate edges are needed; the certificate below adds any missing ones.
        K0 = 2 if o.kind == "1d" else 12
    mr, ar = _nearest_allowed(o, of_rows=True)
    mc, ac = _nearest_allowed(o, of_rows=False)
    # units with no allowed partner are dropped (as optmatch's is_matchable)
    okr = np.isfinite(mr)
    okc = np.isfinite(mc)
    # tiny per-edge penalty -> prefer fewer edges on ties (optmatch adds 0.5 resolution units)
    scale = np.nanmax(np.r_[mr[okr], mc[okc], 0.0])
    delta = max(scale, 1.0) * 1e-12
    mr2 = np.where(okr, mr + delta, 0.0)
    mc2 = np.where(okc, mc + delta, 0.0)
    K = K0
    er, ec = _knn(o, K)
    er2, ec2 = _knn(o, K, from_rows=False)
    er, ec = _union_edges(er, ec, er2, ec2, nc)
    for _ in range(max_iter):
        d = o.dist(er, ec) + delta
        red = d - mr2[er] - mc2[ec]
        rr, cc, cost = er, ec, red
        # dummy column per row (cost 0)
        rr = np.r_[rr, np.arange(nr)]
        cc = np.r_[cc, nc + np.arange(nr)]
        cost = np.r_[cost, np.zeros(nr)]
        col4row, row4col, u, v, failed = solve_assignment(nr, nc + nr, rr, cc, cost)
        if o.kind == "dense":
            break
        a = mr2 + u
        b = mc2 + v[:nc]
        a_ = np.where(okr, a, -np.inf)
        b_ = np.where(okc, b, -np.inf)
        vr, vc = _violations(o, -a_ + delta, -b_, row_rad=np.maximum(2 * a_, 0),
                             col_rad=np.maximum(2 * b_, 0))
        if not len(vr):
            break
        er, ec, grew = _grow(er, ec, vr, vc, nc)
        if not grew:
            break
    # build cover: matched edges + cheapest edge for every uncovered unit
    edges_r, edges_c = [], []
    matched = col4row < nc
    mr_idx = np.nonzero(matched)[0]
    edges_r.append(mr_idx)
    edges_c.append(col4row[mr_idx])
    cov_r = np.zeros(nr, bool)
    cov_c = np.zeros(nc, bool)
    cov_r[mr_idx] = True
    cov_c[col4row[mr_idx]] = True
    ur = np.nonzero(~cov_r & okr)[0]
    edges_r.append(ur)
    edges_c.append(ar[ur])
    uc = np.nonzero(~cov_c & okc)[0]
    edges_r.append(ac[uc])
    edges_c.append(uc)
    E_r = np.concatenate(edges_r)
    E_c = np.concatenate(edges_c)
    E_r, E_c = _star_prune(o, nr, nc, E_r, E_c)
    return _components(nr, nc, E_r, E_c)


@njit(cache=True)
def _star_prune_kernel(E_r, E_c, d, nr, nc):
    keep = np.ones(E_r.shape[0], np.bool_)
    degr = np.zeros(nr, np.int64)
    degc = np.zeros(nc, np.int64)
    for k in range(E_r.shape[0]):
        degr[E_r[k]] += 1
        degc[E_c[k]] += 1
    order = np.argsort(-d)
    for q in range(order.shape[0]):
        k = order[q]
        if degr[E_r[k]] > 1 and degc[E_c[k]] > 1:
            keep[k] = False
            degr[E_r[k]] -= 1
            degc[E_c[k]] -= 1
    return keep


def _star_prune(o, nr, nc, E_r, E_c):
    """Drop edges whose two endpoints both have other partners (never raises cost);
    leaves a star forest = valid full-matching subclasses."""
    E_r = np.asarray(E_r, np.int64)
    E_c = np.asarray(E_c, np.int64)
    if not len(E_r):
        return E_r, E_c
    key = np.unique(E_r * nc + E_c)
    E_r, E_c = key // nc, key % nc
    d = o.dist(E_r, E_c).astype(float)
    keep = _star_prune_kernel(E_r, E_c, d, nr, nc)
    return E_r[keep], E_c[keep]


def _components(nr, nc, E_r, E_c):
    g = sparse.coo_matrix((np.ones(len(E_r)), (E_r, nr + E_c)), shape=(nr + nc, nr + nc))
    ncomp, lab = connected_components(g, directed=False)
    deg = np.bincount(np.r_[E_r, nr + E_c], minlength=nr + nc)
    lab = np.where(deg > 0, lab, -1)
    return lab[:nr], lab[nr:]


def full_match_flow(o: Oracle, min_controls, max_controls, omit_fraction=None, K0=12,
                    max_iter=30):
    """optmatch's solve_reg_fm_prob()/fmatch() network (Hansen & Klopfer 2006), solved
    with HiGHS on a sparse certified graph. min/max are controls per treated (> 0)."""
    from scipy.optimize import linprog
    nr0, nc0 = len(o.rows), len(o.cols)
    mr, _ = _nearest_allowed(o, of_rows=True)
    mc, _ = _nearest_allowed(o, of_rows=False)
    okr, okc = np.isfinite(mr), np.isfinite(mc)
    if not okr.any() or not okc.any():
        return -np.ones(nr0, np.int64), -np.ones(nc0, np.int64)
    rmap = np.nonzero(okr)[0]
    cmap = np.nonzero(okc)[0]
    o2 = Oracle(o.rows[rmap], o.cols[cmap], x=o.x, Z=o.Z, Dm=o.Dm, frow=o.frow, ccol=o.ccol,
                A=o.A, C=o.C, cw=o.cw, ps=o.ps, ps_cal=o.ps_cal if o.has_ps_cal else None,
                dm_cal=o.dm_cal)
    nt, nc = len(rmap), len(cmap)
    f = 1.0
    if omit_fraction is not None and omit_fraction > 0:
        # controls implicitly omitted already count toward omit.fraction (optmatch)
        orig_omit = omit_fraction * nc0
        already = nc0 - nc
        of = (orig_omit - already) / nc
        f = 1.0 - of if of > 0 else 1.0
    min_controls = max(min_controls, 1.0 / nt)
    mxc = nc if not np.isfinite(max_controls) else int(min(np.ceil(max_controls - 1e-12), nc))
    mnc = max(1, int(np.floor(min_controls + 1e-12)))
    mxr = int(min(np.ceil(1 / min_controls - 1e-12), nt))
    if mnc > 1:
        mxr = 1
    n_mc = int(round(nc * f))
    if (mxr > 1 and nt / mxr > n_mc) or (mxr == 1 and nt * mnc > n_mc) or (nt * mxc < n_mc):
        return -np.ones(nr0, np.int64), -np.ones(nc0, np.int64)
    if mxr == 1 and nc * (nt * mxc + nc - n_mc) <= 30_000_000:
        # each control joins at most one treated unit: a transportation problem, solved
        # exactly as an assignment of controls to treated "slots" (dense, small problems)
        lr, lc = _slot_assignment(o2, nt, nc, mnc, mxc, n_mc)
        out_r = -np.ones(nr0, np.int64)
        out_c = -np.ones(nc0, np.int64)
        out_r[rmap] = lr
        out_c[cmap] = lc
        return out_r, out_c
    scale = max(np.nanmax(np.r_[mr[okr], mc[okc]]), 1.0)
    delta = scale * 1e-9
    K = K0
    er, ec = _knn(o2, K)
    er2, ec2 = _knn(o2, K, from_rows=False)
    er, ec = _union_edges(er, ec, er2, ec2, nc)
    End, Sink = nt + nc, nt + nc + 1
    nnodes = nt + nc + 2
    for it in range(max_iter):
        ne = len(er)
        src = np.r_[er, np.arange(nt), nt + np.arange(nc), nt + np.arange(nc)]
        dst = np.r_[nt + ec, np.full(nt, End), np.full(nc, End), np.full(nc, Sink)]
        cap = np.r_[np.ones(ne), np.full(nt, mxc - mnc), np.full(nc, mxr - 1), np.ones(nc)].astype(float)
        cost = np.r_[o2.dist(er, ec) + delta, np.zeros(nt + 2 * nc)]
        na = len(src)
        Aeq = sparse.csr_matrix((np.r_[np.ones(na), -np.ones(na)],
                                 (np.r_[src, dst], np.r_[np.arange(na), np.arange(na)])),
                                shape=(nnodes, na))
        b = np.r_[np.full(nt, mxc), np.zeros(nc), -(mxc * nt - n_mc), -n_mc].astype(float)
        res = linprog(cost, A_eq=Aeq, b_eq=b, bounds=np.c_[np.zeros(na), cap],
                      method="highs-ds")
        if res.status == 2:  # infeasible on sparse graph -> densify
            if K >= nc:
                return -np.ones(nr0, np.int64), -np.ones(nc0, np.int64)
            K = min(nc, K * 4)
            er2, ec2 = _knn(o2, K)
            er, ec = _union_edges(er, ec, er2, ec2, nc)
            continue
        if res.status != 0:
            raise RuntimeError(f"min-cost flow failed: {res.message}")
        x = np.round(res.x).astype(int)
        y = res.eqlin.marginals
        # reduced cost of arc a->b: cost - (y[a] - y[b]) (HiGHS marginal convention)
        rc_used = cost[:ne] - (y[er] - y[nt + ec])
        if np.abs(rc_used[(x[:ne] > 0) & (x[:ne] < 1)]).max(initial=0) > 1e-6:
            y = -y
        if o2.kind == "dense":
            break
        # violation for missing arc r->c: d + delta - y_r + y_c < 0
        yr, yc = y[:nt], y[nt:nt + nc]
        Y = np.median(yr)
        a = yr - Y
        bb = Y - yc
        vr, vc = _violations(o2, -a + delta, -bb, row_rad=np.maximum(2 * a, 0),
                             col_rad=np.maximum(2 * bb, 0), tol=1e-7)
        if not len(vr):
            break
        er, ec, grew = _grow(er, ec, vr, vc, nc)
        if not grew:
            break
    used = x[:ne] > 0
    E_r, E_c = er[used], ec[used]
    if mxr > 1:
        E_r, E_c = _star_prune(o2, nt, nc, E_r, E_c)
    lr, lc = _components(nt, nc, E_r, E_c)
    out_r = -np.ones(nr0, np.int64)
    out_c = -np.ones(nc0, np.int64)
    out_r[rmap] = lr
    out_c[cmap] = lc
    return out_r, out_c


def _slot_assignment(o, nt, nc, mnc, mxc, n_mc):
    """Controls to treated units, each treated unit taking between mnc and mxc controls and
    n_mc controls used in total, minimizing the total distance. Treated unit t gets mxc slots,
    the first mnc of which carry a large bonus so they are always filled when possible; nc - n_mc
    zero-cost dummy slots absorb the controls left unused."""
    from scipy.optimize import linear_sum_assignment
    ri = np.repeat(np.arange(nt), nc)
    cj = np.tile(np.arange(nc), nt)
    D = o.dist(ri, cj).reshape(nt, nc).T            # controls x treated
    ok = o.allowed(ri, cj).reshape(nt, nc).T if hasattr(o, "allowed") else np.isfinite(D)
    finite = np.isfinite(D) & ok
    big = (np.abs(D[finite]).sum() + 1.0) * 4.0 if finite.any() else 1.0
    Dm = np.where(finite, D, big * 4.0)
    cols = [Dm - big if k < mnc else Dm for k in range(mxc)]
    C = np.concatenate([np.stack(cols, axis=2).reshape(nc, nt * mxc),
                        np.zeros((nc, nc - n_mc))], axis=1)
    rows_c, slot = linear_sum_assignment(C)
    lr = -np.ones(nt, np.int64)
    lc = -np.ones(nc, np.int64)
    real = slot < nt * mxc
    tr = slot[real] // mxc
    good = finite[rows_c[real], tr]
    lc[rows_c[real][good]] = tr[good]
    lr[np.unique(tr[good])] = np.unique(tr[good])
    return lr, lc


def fullmatch(o: Oracle, min_controls=0.0, max_controls=np.inf, omit_fraction=None):
    """optmatch::fullmatch() semantics for one subproblem, incl. flipping and the
    'fullmatch_try_recovery' step. Returns (row labels, col labels)."""
    nrow, ncol = len(o.rows), len(o.cols)
    unconstrained = (min_controls <= 0 and not np.isfinite(max_controls)
                     and (omit_fraction is None or omit_fraction == 0))
    if unconstrained:
        return full_match_unconstrained(o)

    def _fm(mn, mx, omf):
        if (omf is None and mx > 0.5) or (omf is not None and omf >= 0):
            maxc = min(mx, ncol)
            minc = max(mn, 1.0 / nrow)
            return full_match_flow(o, minc, maxc, omit_fraction=omf)
        ot = _transpose(o)
        maxc = min(1.0 / mn if mn > 0 else np.inf, nrow)
        minc = max(1.0 / mx, 1.0 / ncol)
        lc, lr = full_match_flow(ot, minc, maxc, omit_fraction=None if omf is None else -omf)
        return lr, lc

    if max_controls * nrow >= ncol * (1 - (omit_fraction or 0)):
        lr, lc = _fm(min_controls, max_controls, omit_fraction)
        if (lr >= 0).any():
            return lr, lc
    else:
        lr = lc = None
    if np.isfinite(max_controls) and max_controls >= 1:
        tr, tcl = _fm(min_controls, np.inf, omit_fraction)
        num = 0
        for s_ in np.unique(tr[tr >= 0]):
            num += min((tcl == s_).sum(), max_controls)
        if num == 0:
            return _fm(min_controls, max_controls, omit_fraction) if lr is None else (lr, lc)
        new_omf = 1 - num / ncol
        return _fm(min_controls, max_controls, new_omf)
    if lr is None:
        lr, lc = _fm(min_controls, max_controls, omit_fraction)
    return lr, lc


# ============================================================================ MatchIt drivers

def _setup(ctx, focal):
    t01 = (ctx.treat == focal).astype(np.int8)
    keep = ~ctx.discarded
    n = len(t01)
    if ctx.exact is not None:
        ex = ctx.exact
    else:
        ex = np.zeros(n, np.int64)
    return t01, keep, ex


def _oracle_for(ctx, rows, cols, t01, focal, caliper=None, cov_cal=None):
    A = ctx.antiexact
    C = cw = None
    if cov_cal:
        names = list(cov_cal)
        C = np.ascontiguousarray(ctx.caliper_covs[names].values, float)
        cw = np.array([cov_cal[k] for k in names], float)
    if ctx.distance_mat is not None:
        Dm = ctx.distance_mat if focal == 1 else ctx.distance_mat.T
        n = len(t01)
        frow = -np.ones(n, np.int64)
        frow[np.nonzero(t01 == 1)[0]] = np.arange((t01 == 1).sum())
        ccol = -np.ones(n, np.int64)
        ccol[np.nonzero(t01 == 0)[0]] = np.arange((t01 == 0).sum())
        return Oracle(rows, cols, Dm=Dm, frow=frow, ccol=ccol, A=A, C=C, cw=cw, dm_cal=caliper)
    if ctx.mahcovs is not None:
        ps = ctx.distance
        return Oracle(rows, cols, Z=np.ascontiguousarray(ctx.mahcovs, float), A=A, C=C, cw=cw,
                      ps=ps, ps_cal=caliper if ps is not None else None)
    return Oracle(rows, cols, x=np.asarray(ctx.distance, float), A=A, C=C, cw=cw,
                  ps=np.asarray(ctx.distance, float), ps_cal=caliper)


def _transpose(o: Oracle):
    """Swap roles of rows and columns (for strata with fewer controls than treated)."""
    if o.kind == "dense":
        n = len(o.frow)
        return Oracle(o.cols, o.rows, Dm=o.Dm.T, frow=o.ccol, ccol=o.frow, A=o.A, C=o.C, cw=o.cw,
                      dm_cal=o.dm_cal)
    return Oracle(o.cols, o.rows, x=o.x, Z=o.Z, A=o.A, C=o.C, cw=o.cw, ps=o.ps,
                  ps_cal=o.ps_cal if o.has_ps_cal else None)


def matchit2optimal(ctx):
    est = ctx.estimand
    if est not in ("ATT", "ATC"):
        raise ValueError("estimand must be 'ATT' or 'ATC' for method = 'optimal'")
    focal = 0 if est == "ATC" else 1
    tc = ("control", "treated") if focal == 0 else ("treated", "control")
    if ctx.caliper:
        warnings.warn("calipers are currently not compatible with method = 'optimal' and will be ignored",
                      UserWarning)
    t01, keep, ex = _setup(ctx, focal)
    n = len(t01)
    ratio = ctx.ratio
    min_c, max_c = ctx.min_controls, ctx.max_controls
    variable = max_c is not None
    if not variable:
        min_c = max_c = ratio
    sub = -np.ones(n, np.int64)
    next_lab = 0
    strata = np.unique(ex[keep])
    any_lt1 = any_ltr = False
    for s in strata:
        ins = keep & (ex == s)
        rows = np.nonzero(ins & (t01 == 1))[0]
        cols = np.nonzero(ins & (t01 == 0))[0]
        if len(rows) == 0 or len(cols) == 0:
            continue
        e_ratio = len(cols) / len(rows)
        o = _oracle_for(ctx, rows, cols, t01, focal)
        if e_ratio < 1:
            any_lt1 = True
            ot = _transpose(o)
            a, failed = pair_match(ot, 1)
            for i_loc in range(len(ot.rows)):
                j = a[i_loc, 0]
                if j < 0:
                    continue
                sub[ot.rows[i_loc]] = next_lab
                sub[ot.cols[j]] = next_lab
                next_lab += 1
            continue
        if e_ratio < ratio:
            any_ltr = True
            r_, mn_, mx_ = e_ratio, min(min_c, np.floor(e_ratio)), max_c
        else:
            r_, mn_, mx_ = ratio, min_c, max_c
        if (not variable and e_ratio >= ratio) or (mn_ == mx_ == r_ and float(r_).is_integer()):
            a, failed = pair_match(o, int(r_))
            for i_loc in range(len(rows)):
                js = a[i_loc][a[i_loc] >= 0]
                if not len(js):
                    continue
                sub[rows[i_loc]] = next_lab
                sub[cols[js]] = next_lab
                next_lab += 1
        else:
            omit = 1 - r_ * len(rows) / len(cols)
            if abs(omit) < 1e-9:      # e.g. r_ = n_controls / n_treated: no controls omitted
                omit = 0.0
            lr, lc = fullmatch(o, mn_, mx_, omit)
            base = next_lab
            if (lr >= 0).any() or (lc >= 0).any():
                sub[rows[lr >= 0]] = base + lr[lr >= 0]
                sub[cols[lc >= 0]] = base + lc[lc >= 0]
                next_lab = base + int(max(lr.max(), lc.max())) + 1
    if any_lt1:
        warnings.warn(f"fewer {tc[1]} units than {tc[0]} units; not all {tc[0]} units will get a match",
                      UserWarning)
    elif any_ltr:
        warnings.warn(f"not all {tc[0]} units will get {ratio} matches", UserWarning)
    if (sub < 0).all():
        raise ValueError("No matches were found")
    sub = _relabel(sub)
    mm, focal_idx = mm_from_subclass(sub, t01, focal=1)
    w = weights_from_subclass(sub, ctx.treat if focal == 1 else ctx.treat, est)
    return dict(subclass=sub, weights=w, match_matrix=mm, focal_idx=focal_idx)


def _relabel(sub):
    out = -np.ones_like(sub)
    ok = sub >= 0
    if ok.any():
        _, inv = np.unique(sub[ok], return_inverse=True)
        out[ok] = inv
    return out


def matchit2full(ctx):
    est = ctx.estimand
    if est not in ("ATT", "ATC", "ATE"):
        raise ValueError("estimand must be 'ATT', 'ATC' or 'ATE' for method = 'full'")
    focal = 0 if est == "ATC" else 1
    t01, keep, ex = _setup(ctx, focal)
    n = len(t01)
    min_c, max_c = ctx.min_controls, ctx.max_controls
    kw = ctx.kwargs
    omit = kw.get("omit_fraction")
    mean_c = kw.get("mean_controls")
    cal = dict(ctx.caliper or {})
    if cal and min_c != 0:
        warnings.warn("calipers with min_controls != 0 may make the problem infeasible", UserWarning)
    ps_cal = cal.pop("", None)
    sub = -np.ones(n, np.int64)
    next_lab = 0
    for s in np.unique(ex[keep]):
        ins = keep & (ex == s)
        rows = np.nonzero(ins & (t01 == 1))[0]
        cols = np.nonzero(ins & (t01 == 0))[0]
        if len(rows) == 0 or len(cols) == 0:
            continue
        o = _oracle_for(ctx, rows, cols, t01, focal, caliper=ps_cal, cov_cal=cal or None)
        omit_s = omit
        if mean_c is not None:
            omit_s = 1 - mean_c * len(rows) / len(cols)
        lr, lc = fullmatch(o, min_c, max_c, omit_s)
        if (lr >= 0).any() or (lc >= 0).any():
            sub[rows[lr >= 0]] = next_lab + lr[lr >= 0]
            sub[cols[lc >= 0]] = next_lab + lc[lc >= 0]
            next_lab += int(max(lr.max(), lc.max())) + 1
    if (sub < 0).all():
        raise ValueError("No matches were found")
    sub = _relabel(sub)
    w = weights_from_subclass(sub, ctx.treat, est, ctx.s_weights)
    return dict(subclass=sub, weights=w)
