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

from ._threads import workers as _workers
import warnings
import numpy as np
from numba import njit
from scipy import sparse
from scipy.sparse.csgraph import connected_components

from ._lap import solve_assignment
from ._solverinfo import record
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
    _, idx = tree.query(Q, k=kk, workers=_workers())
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
        dd, ii = tree.query(Q[todo], k=k, workers=_workers())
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
            nb = tree.query_ball_point(Q[sel], r=np.minimum(rad[sel], 1e300), workers=_workers(),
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


TOL_REL = 1e-9        # certification tolerance, relative to the largest candidate distance
MAX_ROUNDS = 10_000   # safety limit on certification rounds (each round adds >= 1 new edge)
EPS = np.finfo(float).eps


def _tol(cost):
    """Absolute tolerance for reduced costs: TOL_REL times the largest distance in the graph.
    Scale invariant: multiplying all distances by s multiplies the tolerance by s."""
    c = np.abs(np.asarray(cost, float))
    c = c[np.isfinite(c)]
    m = float(c.max()) if c.size else 0.0
    return TOL_REL * m if m > 0 else 1e-300


def _scale(cost):
    """Positive scale for normalizing costs before arithmetic (largest finite |cost|)."""
    c = np.abs(np.asarray(cost, float))
    c = c[np.isfinite(c)]
    m = float(c.max()) if c.size else 0.0
    return m if m > 0 else 1.0


def _fp_slack(n_terms, scale):
    """Rounding allowance when two sums of the same n_terms-sized design are compared:
    a few ulps per term at the cost scale. Far below the certification tolerance."""
    return 64.0 * EPS * max(int(n_terms), 1) * scale


def _assign_scaled(nr, nc, rr, cc, cost):
    """solve_assignment on costs divided by their largest finite magnitude; potentials are
    returned in the original units."""
    s = _scale(cost)
    col4row, row4col, u, v, failed = solve_assignment(nr, nc, rr, cc, np.asarray(cost) / s)
    return col4row, row4col, u * s, v * s, failed


def _max_partial_assignment(nslots, nc, rr, cc, cost):
    """Maximum-cardinality assignment of minimum cost on a complete edge list (all allowed
    pairs). Every row slot gets a private dummy column whose normalized cost exceeds the
    largest possible total real cost, so the optimum first maximizes the number of real
    assignments and then minimizes their cost (exact lexicographic order).
    Returns (col4row with -1 for unmatched, gap, lower bound of the real cost)."""
    s = _scale(cost)
    big = float(nslots + 1)                     # normalized real costs are <= 1 each
    rr2 = np.r_[rr, np.arange(nslots)]
    cc2 = np.r_[cc, nc + np.arange(nslots)]
    c2 = np.r_[np.asarray(cost) / s, np.full(nslots, big)]
    col4row, row4col, u, v, failed = solve_assignment(nslots, nc + nslots, rr2, cc2, c2)
    if len(failed):                              # cannot happen: every slot has a dummy
        raise RuntimeError("partial assignment failed")
    real = col4row < nc
    prim = float(c2[col4row[rr2] == cc2].sum())
    dual = float(u.sum() + v.sum())
    n_dummy = int((~real).sum())
    out = np.where(real, col4row, -1)
    return out, (prim - dual) * s, (dual - n_dummy * big) * s


def pair_match(o: Oracle, ratio, K0=None, max_iter=MAX_ROUNDS, problem="optimal pair matching"):
    """Optimal fixed-ratio matching: each row gets exactly `ratio` columns when feasible.

    Returns col assignment array of shape (nr, ratio) with local col indices (-1 if none).
    Certification: with dual potentials u (rows, one per copy) and v <= 0 (columns) from the
    sparse solve, every allowed pair outside the graph must satisfy d - max_k u_ik - v_j >= -tol.
    Because v <= 0, a violating pair has d < max_k u_ik, so a search of radius max_k u_ik around
    each row finds every violation. Lowering every row potential by tol then gives a feasible
    dual, so the returned cost is within (number of row slots) x tol of the optimum.

    Infeasible problems (no assignment of every row slot exists, e.g. antiexact or infinite
    distances violating Hall's condition): once the candidate graph holds every allowed pair,
    a maximum-cardinality matching of minimum cost at that cardinality is returned, with
    status 'optimal (maximum partial matching)' and a warning.
    """
    nr, nc = len(o.rows), len(o.cols)
    nslots = nr * ratio
    unconstrained = not (o.A.shape[1] or o.cw.shape[0] or o.has_ps_cal)
    if o.kind == "1d" and unconstrained and nc >= ratio * nr:
        from ._line import line_pair_match
        a = line_pair_match(o.x[o.rows], o.x[o.cols], ratio)
        _record_pair(problem, "optimal (exact algorithm)", "line flow", nr, nc, ratio, o, a,
                     rounds=0, edges=0, min_rc=np.nan, gap=np.nan, tol=0.0, lower=None,
                     message="", certificate="exact combinatorial algorithm on the line; no LP "
                                             "lower bound is returned on this branch")
        return a, np.zeros(0, np.int64)
    K = K0 or max(8, 4 * ratio + 4)
    er, ec = _knn(o, K)
    if o.kind != "dense":
        er2, ec2 = _knn(o, max(2, ratio + 1), from_rows=False)
        er, ec = _union_edges(er, ec, er2, ec2, nc)
        gr, gc = _greedy_seed(o, ratio)
        er, ec = _union_edges(er, ec, gr, gc, nc)
    status, msg, rounds = None, "", 0
    min_rc = np.nan
    partial = None
    while True:
        rounds += 1
        rr = (er[:, None] * ratio + np.arange(ratio)[None, :]).ravel()
        cc = np.repeat(ec, ratio)
        d_e = o.dist(er, ec)
        cost = np.repeat(d_e, ratio)
        col4row, row4col, u, v, failed = _assign_scaled(nslots, nc, rr, cc, cost)
        tol = _tol(d_e)
        rc = cost - u[rr] - v[cc]
        min_rc = float(rc.min()) if rc.size else np.nan
        if len(failed):
            if o.kind != "dense" and K < nc:
                K = min(nc, K * 4)
                er2, ec2 = _knn(o, K)
                er, ec = _union_edges(er, ec, er2, ec2, nc)
                continue
            # the graph now holds every allowed pair: no complete assignment exists
            col4row, pgap, plow = _max_partial_assignment(nslots, nc, rr, cc, cost)
            n_un = int((col4row < 0).sum())
            partial = (pgap, plow)
            status = "optimal (maximum partial matching)"
            msg = (f"{n_un} of {nslots} required matches are impossible under the matching "
                   "constraints; returned a maximum-cardinality matching of minimum cost")
            warnings.warn(f"{problem}: {msg}", UserWarning, stacklevel=3)
            break
        if o.kind == "dense":
            status = "optimal (dense)"
            break
        urow = u.reshape(nr, ratio).max(1)
        vr, vc = _violations(o, -urow, -v, row_rad=np.maximum(urow, 0), col_rad=None, tol=tol)
        if not len(vr):
            status = "optimal"
            break
        er, ec, grew = _grow(er, ec, vr, vc, nc)
        if not grew:
            status, msg = "not certified", "violating edges already in the graph (numerical)"
            break
        if rounds >= max_iter:
            status, msg = "not certified", f"round limit {max_iter} reached"
            break
    a = col4row.reshape(nr, ratio)
    used = col4row >= 0
    prim = float(o.dist(np.repeat(np.arange(nr), ratio)[used], col4row[used]).sum()) \
        if used.any() else 0.0
    if partial is not None:
        gap, lower = partial
    else:
        # Lagrangian bound of the assignment LP (each row slot takes one column, each column
        # at most one slot): any feasible assignment costs at least
        # sum(u) + sum(min(v, 0)) + nslots * min(0, smallest reduced cost). On the candidate
        # graph the smallest reduced cost is min_rc; pairs outside it have reduced cost
        # >= -tol once the pricing search finds no violation.
        slack = _fp_slack(nslots + nc, _scale(d_e))
        if status in ("optimal", "optimal (dense)"):
            worst = min(0.0, min_rc if np.isfinite(min_rc) else 0.0,
                        -tol if status == "optimal" else 0.0)
            lower = float(u.sum() + np.minimum(v, 0).sum() + nslots * worst - slack)
            gap = prim - lower
            if gap > nslots * tol + 2 * slack:
                status, msg = "not certified", f"duality gap {gap:.3g} exceeds the tolerance"
        else:
            lower, gap = None, np.nan
    _record_pair(problem, status, "sparse assignment", nr, nc, ratio, o, a, rounds=rounds,
                 edges=len(er), min_rc=min_rc, gap=gap, tol=tol, lower=lower, message=msg)
    return a, (np.nonzero(col4row < 0)[0] if partial is not None else np.zeros(0, np.int64))


def _record_pair(problem, status, algo, nr, nc, ratio, o, a, rounds, edges, min_rc, gap, tol,
                 lower, message, certificate=None):
    used = a[a >= 0]
    rows = np.repeat(np.arange(nr), a.shape[1])[(a >= 0).ravel()]
    obj = float(o.dist(rows, used).sum()) if len(used) else 0.0
    record(problem=problem, status=status, algorithm=algo, n_rows=nr, n_cols=nc, ratio=ratio,
           n_required=nr * ratio, n_matched=int(len(used)), objective=obj, lower_bound=lower,
           rounds=rounds, graph_edges=edges, min_reduced_cost=min_rc, duality_gap=gap,
           tolerance=tol, message=message,
           **({"certificate": certificate} if certificate else {}))


# ============================================================================ full matching

def _cover_cost(o, rows_m, cols_m, nr, nc, okr, okc, mr, mc):
    cov_r = np.zeros(nr, bool)
    cov_c = np.zeros(nc, bool)
    cov_r[rows_m] = True
    cov_c[cols_m] = True
    c = float(o.dist(rows_m, cols_m).sum()) if len(rows_m) else 0.0
    return c + float(mr[~cov_r & okr].sum()) + float(mc[~cov_c & okc].sum())


def _tight_max_matching(nr, nc, er, ec, red, u, v, tol):
    """Among optimal solutions of the edge-cover assignment on the candidate graph, one with
    the most real matches (= the fewest cover edges). Uses only edges whose reduced cost is
    within tol of zero (complementary slackness) and forces every column with a strictly
    negative potential to stay matched. Integer costs, so the secondary problem is solved
    exactly; the caller checks that the primary cost did not rise."""
    rc = red - u[er] - v[ec]
    tight = np.abs(rc) <= tol
    dummy_tight = np.abs(-u - v[nc:nc + nr]) <= tol
    must = v[:nc] < -tol
    B = float(nr + 1)
    w = -(1.0 + B * must[ec[tight]])
    rr = np.r_[er[tight], np.nonzero(dummy_tight)[0]]
    cc = np.r_[ec[tight], nc + np.nonzero(dummy_tight)[0]]
    cost = np.r_[w, np.zeros(int(dummy_tight.sum()))]
    col4row, row4col, _, _, failed = solve_assignment(nr, nc + nr, rr, cc, cost)
    if len(failed) or not (row4col[:nc][must] >= 0).all():
        return None
    return col4row


def full_match_unconstrained(o: Oracle, K0=None, max_iter=MAX_ROUNDS,
                             problem="optimal full matching"):
    """Optimal full matching with no ratio constraints = minimum-cost edge cover (stars).

    Reduction: cover cost = sum of each unit's cheapest edge + min over matchings M of
    sum_{(r,c) in M} (d_rc - m_r - m_c), solved as an assignment with one zero-cost dummy
    column per row. Primary objective: the original distances, certified by LP duality to
    within (number of rows) x tol. Secondary (ties only): the fewest edges, searched among the
    optimal solutions on the final candidate graph only; it is accepted only if the returned
    cost does not exceed the primary cost (up to floating-point rounding of the sums).

    Returns subclass labels for (rows, cols) local units (-1 = unmatched).
    """
    nr, nc = len(o.rows), len(o.cols)
    if K0 is None:
        K0 = 2 if o.kind == "1d" else 12
    mr, ar = _nearest_allowed(o, of_rows=True)
    mc, ac = _nearest_allowed(o, of_rows=False)
    okr = np.isfinite(mr)    # units with no allowed partner are dropped (optmatch)
    okc = np.isfinite(mc)
    mr2 = np.where(okr, mr, 0.0)
    mc2 = np.where(okc, mc, 0.0)
    er, ec = _knn(o, K0)
    er2, ec2 = _knn(o, K0, from_rows=False)
    er, ec = _union_edges(er, ec, er2, ec2, nc)
    status, msg, rounds = None, "", 0
    while True:
        rounds += 1
        d = o.dist(er, ec)
        red = d - mr2[er] - mc2[ec]
        rr = np.r_[er, np.arange(nr)]
        cc = np.r_[ec, nc + np.arange(nr)]
        cost = np.r_[red, np.zeros(nr)]
        col4row, row4col, u, v, failed = _assign_scaled(nr, nc + nr, rr, cc, cost)
        tol = _tol(np.r_[d, mr2, mc2])
        if o.kind == "dense":
            status = "optimal (dense)"
            break
        a_ = np.where(okr, mr2 + u, -np.inf)
        b_ = np.where(okc, mc2 + v[:nc], -np.inf)
        # missing edge (r, c) violates when d - a_r - b_c < -tol; then d < 2 max(a_r, b_c)
        vr, vc = _violations(o, -a_, -b_, row_rad=np.maximum(2 * a_, 0),
                             col_rad=np.maximum(2 * b_, 0), tol=tol)
        if not len(vr):
            status = "optimal"
            break
        er, ec, grew = _grow(er, ec, vr, vc, nc)
        if not grew:
            status, msg = "not certified", "violating edges already in the graph (numerical)"
            break
        if rounds >= max_iter:
            status, msg = "not certified", f"round limit {max_iter} reached"
            break
    rcs = cost - u[rr] - v[cc]
    min_rc = float(rcs.min()) if rcs.size else np.nan
    dual = float(u.sum() + v.sum())
    gap = float(cost[col4row[rr] == cc].sum() - dual)
    base = float(mr2[okr].sum() + mc2[okc].sum())
    scale = _scale(np.r_[d, mr2, mc2])
    slack = _fp_slack(nr + nc, scale)
    m1 = col4row < nc
    obj1 = _cover_cost(o, np.nonzero(m1)[0], col4row[m1], nr, nc, okr, okc, mr, mc)
    # secondary criterion: most matched pairs among the optimal solutions on the graph.
    # Tight edges are first taken within the certification tolerance, then (if that would
    # raise the cost) within rounding level only; otherwise the primary solution is kept.
    secondary = "skipped (no tight solution)"
    for t2, label in ((tol, "fewest edges on the candidate graph"),
                      (slack, "fewest edges on the candidate graph (exact ties)")):
        c2 = _tight_max_matching(nr, nc, er, ec, red, u, v, t2)
        if c2 is None:
            continue
        m2 = c2 < nc
        obj2 = _cover_cost(o, np.nonzero(m2)[0], c2[m2], nr, nc, okr, okc, mr, mc)
        if obj2 <= obj1 + slack:
            col4row, secondary = c2, label
            break
        secondary = "skipped (would raise the cost)"
    # build cover: matched edges + cheapest edge for every uncovered unit
    matched = col4row < nc
    mr_idx = np.nonzero(matched)[0]
    cov_r = np.zeros(nr, bool)
    cov_c = np.zeros(nc, bool)
    cov_r[mr_idx] = True
    cov_c[col4row[mr_idx]] = True
    ur = np.nonzero(~cov_r & okr)[0]
    uc = np.nonzero(~cov_c & okc)[0]
    E_r = np.concatenate([mr_idx, ur, ac[uc]])
    E_c = np.concatenate([col4row[mr_idx], ar[ur], uc])
    E_r, E_c = _star_prune(o, nr, nc, E_r, E_c)
    obj = float(o.dist(E_r, E_c).sum()) if len(E_r) else 0.0
    # certify the returned design against a Lagrangian bound of the primary problem: each
    # row takes one column (real or its dummy), each column at most one row, so any cover
    # costs at least base + sum(u) + sum(min(v, 0)) + nr * min(0, smallest reduced cost),
    # with pairs outside a sparse graph at reduced cost >= -tol after pricing
    if status in ("optimal", "optimal (dense)"):
        worst = min(0.0, min_rc if np.isfinite(min_rc) else 0.0,
                    -tol if status == "optimal" else 0.0)
        lower = float(base + u.sum() + np.minimum(v, 0).sum() + nr * worst - 2 * slack)
        if obj - lower > nr * tol + 4 * slack:
            status, msg = "not certified", f"returned cost exceeds the lower bound by {obj - lower:.3g}"
    else:
        lower = None
    record(problem=problem, status=status, algorithm="edge cover via sparse assignment",
           n_rows=nr, n_cols=nc, objective=obj, primary_objective=obj1, lower_bound=lower,
           rounds=rounds, graph_edges=len(er), cover_edges=len(E_r), min_reduced_cost=min_rc,
           assignment_residual=gap, tolerance=tol, tie_break=secondary, message=msg)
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
    """Drop edges whose two endpoints both have other partners. Distances are nonnegative,
    so the cost never rises and the edge set stays a cover; the result is a star forest,
    i.e. valid full-matching subclasses."""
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


def _flow_lp(cost, Aeq, b, lo, hi):
    from scipy.optimize import linprog
    return linprog(cost, A_eq=Aeq, b_eq=b, bounds=np.c_[lo, hi], method="highs-ds")


def full_match_flow(o: Oracle, min_controls, max_controls, omit_fraction=None, K0=12,
                    max_iter=MAX_ROUNDS, problem="constrained full matching"):
    """optmatch's solve_reg_fm_prob()/fmatch() network (Hansen & Klopfer 2006), solved
    with HiGHS on a sparse certified graph. min/max are controls per treated (> 0).

    Primary objective: total distance of the treated-control arcs. Secondary (ties only):
    the fewest treated-control arcs, found by a second LP that fixes every arc with nonzero
    reduced cost at its bound (complementary slackness), so the primary optimum is kept."""
    nr0, nc0 = len(o.rows), len(o.cols)
    mr, _ = _nearest_allowed(o, of_rows=True)
    mc, _ = _nearest_allowed(o, of_rows=False)
    okr, okc = np.isfinite(mr), np.isfinite(mc)
    if not okr.any() or not okc.any():
        record(problem=problem, status="infeasible", algorithm="min-cost flow (HiGHS)",
               n_rows=nr0, n_cols=nc0, message="no allowed pairs")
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
        record(problem=problem, status="infeasible", algorithm="min-cost flow (HiGHS)",
               n_rows=nr0, n_cols=nc0, message="ratio constraints cannot be met")
        return -np.ones(nr0, np.int64), -np.ones(nc0, np.int64)
    out_r = -np.ones(nr0, np.int64)
    out_c = -np.ones(nc0, np.int64)
    n_sq = nt * mxc + nc - n_mc                      # size of the exact slot problem
    if mxr == 1 and n_sq * (nc if mnc == mxc else n_sq) <= 30_000_000:
        # each control joins at most one treated unit: a transportation problem, solved
        # exactly as a dense assignment of controls to treated "slots"
        lr, lc, n_short = _slot_assignment(o2, nt, nc, mnc, mxc, n_mc)
        used = lc >= 0
        obj = float(o2.dist(lc[used], np.nonzero(used)[0]).sum()) if used.any() else 0.0
        st, ms = "optimal (exact assignment)", ""
        if n_short:
            st = "infeasible (partial matching returned)"
            ms = (f"{n_short} required matches cannot be made under the matching "
                  "constraints; the partial matching returned is not certified")
            warnings.warn(f"{problem}: {ms}", UserWarning, stacklevel=3)
        record(problem=problem, status=st, algorithm="dense slot assignment",
               n_rows=nr0, n_cols=nc0, n_matched_controls=int(used.sum()),
               n_required_controls=int(n_mc), objective=obj, lower_bound=None,
               certificate="exact assignment on the complete slot matrix; no LP lower bound "
                           "is returned on this branch", message=ms)
        out_r[rmap] = lr
        out_c[cmap] = lc
        return out_r, out_c
    K = K0
    er, ec = _knn(o2, K)
    er2, ec2 = _knn(o2, K, from_rows=False)
    er, ec = _union_edges(er, ec, er2, ec2, nc)
    End, Sink = nt + nc, nt + nc + 1
    nnodes = nt + nc + 2
    status, msg, rounds = None, "", 0
    verified = False
    # HiGHS uses absolute tolerances, so costs are divided by a fixed scale (the largest
    # initial candidate distance); this makes the solve invariant to rescaling the distances
    d0 = o2.dist(er, ec)
    d0 = d0[np.isfinite(d0)]
    s = float(d0.max()) if d0.size and d0.max() > 0 else 1.0
    tol = 1e-7                                     # in scaled units (HiGHS dual tolerance)
    while True:
        rounds += 1
        ne = len(er)
        src = np.r_[er, np.arange(nt), nt + np.arange(nc), nt + np.arange(nc)]
        dst = np.r_[nt + ec, np.full(nt, End), np.full(nc, End), np.full(nc, Sink)]
        cap = np.r_[np.ones(ne), np.full(nt, mxc - mnc), np.full(nc, mxr - 1), np.ones(nc)].astype(float)
        d_e = o2.dist(er, ec)
        cost = np.r_[d_e / s, np.zeros(nt + 2 * nc)]
        na = len(src)
        Aeq = sparse.csr_matrix((np.r_[np.ones(na), -np.ones(na)],
                                 (np.r_[src, dst], np.r_[np.arange(na), np.arange(na)])),
                                shape=(nnodes, na))
        b = np.r_[np.full(nt, mxc), np.zeros(nc), -(mxc * nt - n_mc), -n_mc].astype(float)
        res = _flow_lp(cost, Aeq, b, np.zeros(na), cap)
        if res.status == 2:  # infeasible on sparse graph -> densify
            if K >= nc:
                record(problem=problem, status="infeasible", algorithm="min-cost flow (HiGHS)",
                       n_rows=nr0, n_cols=nc0, rounds=rounds, message=res.message)
                return out_r, out_c
            K = min(nc, K * 4)
            er2, ec2 = _knn(o2, K)
            er, ec = _union_edges(er, ec, er2, ec2, nc)
            continue
        if res.status != 0:
            raise RuntimeError(f"min-cost flow failed: {res.message}")
        x = np.round(res.x)
        y = np.asarray(res.eqlin.marginals, float)
        # reduced cost of arc a->b is cost - (y[a] - y[b]) with y = d(objective)/d(b_eq);
        # pick the sign that satisfies complementary slackness on the solved graph
        rcp = cost - (y[src] - y[dst])
        rcm = cost + (y[src] - y[dst])
        def _cs_err(rc):
            e1 = np.maximum(-rc[x < cap - 0.5], 0)    # arcs below capacity need rc >= 0
            e2 = np.maximum(rc[x > 0.5], 0)            # arcs carrying flow need rc <= 0
            return max(e1.max(initial=0), e2.max(initial=0))
        if _cs_err(rcm) < _cs_err(rcp):
            y = -y
            rcp = rcm
        cs_err = _cs_err(rcp)
        if o2.kind == "dense":
            status = "optimal (dense)"
            verified = True
            break
        # missing arc r->c (capacity 1, flow 0) violates when d - y_r + y_c < -tol
        yr, yc = y[:nt], y[nt:nt + nc]
        Y = np.median(yr)
        a = yr - Y
        bb = Y - yc
        # arcs already in the graph may carry flow at capacity (rc <= 0 is optimal there), so
        # they are filtered out; if the per-unit cap of the search was reached, the search is
        # repeated with a larger cap so that filtering cannot hide an omitted violation
        mp = 16
        gkey = er * nc + ec
        while True:
            vr, vc = _violations(o2, -s * a, -s * bb, row_rad=np.maximum(2 * s * a, 0),
                                 col_rad=np.maximum(2 * s * bb, 0), tol=s * tol, max_per=mp)
            hit = len(vr) and (np.bincount(vr, minlength=nt).max() >= mp
                               or np.bincount(vc, minlength=nc).max() >= mp)
            ingraph = np.isin(vr * nc + vc, gkey)
            vr, vc = vr[~ingraph], vc[~ingraph]
            if len(vr) or not hit or mp >= max(nt, nc):
                break
            mp *= 4
        if not len(vr):
            status = "optimal"
            verified = True
            break
        er, ec, grew = _grow(er, ec, vr, vc, nc)
        if not grew:
            status, msg = "not certified", "violating arcs already in the graph (numerical)"
            break
        if rounds >= max_iter:
            status, msg = "not certified", f"round limit {max_iter} reached"
            break
    obj1 = float(o2.dist(er[x[:ne] > 0.5], ec[x[:ne] > 0.5]).sum())
    slack = _fp_slack(ne, s)
    # secondary: fewest treated-control arcs among the optimal flows on the candidate graph;
    # accepted only if the primary cost does not rise (first with the LP tolerance, then with
    # ties at rounding level only)
    c2 = np.r_[np.ones(ne), np.zeros(na - ne)]
    tie = "skipped"
    for tfix, label in ((tol, "fewest arcs on the candidate graph"),
                        (64 * EPS, "fewest arcs on the candidate graph (exact ties)")):
        lo = np.zeros(na)
        hi = cap.copy()
        fix_up = rcp < -tfix
        fix_lo = rcp > tfix
        lo[fix_up] = cap[fix_up]
        hi[fix_lo] = 0.0
        res2 = _flow_lp(c2, Aeq, b, lo, hi)
        if res2.status != 0:
            tie = "skipped (LP status %d)" % res2.status
            continue
        x2 = np.round(res2.x)
        u2 = x2[:ne] > 0.5
        obj2 = float(o2.dist(er[u2], ec[u2]).sum())
        if np.abs(Aeq @ x2 - b).max() < 0.5 and obj2 <= obj1 + slack:
            x, tie = x2, label
            break
        tie = "skipped (would raise the cost)"
    used = x[:ne] > 0.5
    E_r, E_c = er[used], ec[used]
    if mxr > 1:
        E_r, E_c = _star_prune(o2, nt, nc, E_r, E_c)
    obj = float(o2.dist(E_r, E_c).sum()) if len(E_r) else 0.0
    # Lower bound on the optimum of the complete network (Lagrangian dual of the flow LP):
    # for min cost'x subject to Aeq x = b and 0 <= x <= cap, every potential vector y gives
    # cost'x >= b'y + sum_j cap_j min(0, cost_j - A_j'y). It is evaluated with the node
    # potentials of the final solve, with an allowance for rounding in the sum. Arcs outside
    # a sparse candidate graph have reduced cost >= -tol (checked by the pricing search) and
    # together carry at most flow_cap units, the most flow any feasible design sends across
    # treated-control arcs, so they can lower the optimum by at most flow_cap * tol.
    flow_cap = int(min(nt * mxc, nc * mxr))
    lower = None
    if verified:
        def _lagrange(yy):
            rc = cost - (yy[src] - yy[dst])
            val = float(b @ yy + cap @ np.minimum(rc, 0.0))
            err = 16 * EPS * (na + nnodes) * float(np.abs(b) @ np.abs(yy)
                                                  + cap @ (np.abs(cost) + np.abs(yy[src])
                                                           + np.abs(yy[dst])))
            return val - err, err
        cands = [_lagrange(y)] if o2.kind != "dense" else [_lagrange(y), _lagrange(-y)]
        lb, rerr = max(cands)
        if o2.kind != "dense":
            lb -= flow_cap * tol
        lower = float(lb * s)
    # the allowance covers omitted arcs (flow_cap * tol), the tolerance of the LP solver on
    # arcs in the graph (the primal-dual gap of the LP is the sum of rc_j x_j over arcs with
    # positive reduced cost and rc_j (x_j - cap_j) over arcs with negative reduced cost, so
    # at most tol times the capacity of the arcs whose |rc| <= tol) and rounding
    neg_cap = float(cap @ (np.abs(rcp) <= tol)) if verified else 0.0
    allowance = float((flow_cap + neg_cap) * tol * s + (2 * rerr * s if verified else 0.0)
                      + slack)
    gap = float(obj - lower) if lower is not None else np.nan
    if status in ("optimal", "optimal (dense)"):
        if lower is None or not gap <= allowance:
            status, msg = "not certified", (f"returned cost exceeds the lower bound by {gap:.3g}, "
                                            f"more than the allowance {allowance:.3g}")
    record(problem=problem, status=status, algorithm="min-cost flow (HiGHS)", n_rows=nr0,
           n_cols=nc0, objective=obj, primary_objective=obj1, lower_bound=lower,
           duality_gap=gap, allowance=allowance, flow_cap=flow_cap,
           rounds=rounds, graph_edges=ne, complementary_slackness_error=float(cs_err),
           tolerance=tol * s, tie_break=tie, message=msg)
    lr, lc = _components(nt, nc, E_r, E_c)
    out_r[rmap] = lr
    out_c[cmap] = lc
    return out_r, out_c

def _slot_assignment(o, nt, nc, mnc, mxc, n_mc):
    """Controls to treated units, each treated unit taking between mnc and mxc controls and
    n_mc controls used in total, minimizing the total distance (a transportation problem in
    which each control joins at most one treated unit).

    Exact formulation, used whenever the constraints can be met: treated unit t has mxc slots,
    the first mnc required; nc - n_mc "leftover" columns absorb unused controls. Rows are the
    controls plus nt * mxc - n_mc filler rows that may occupy only optional slots or leftover
    columns at zero cost, so the matrix is square and a perfect assignment fills every
    required slot and places every control. Forbidden pairs are infinite. No bonus or penalty
    is added to the distances, so the solve keeps their full precision. When no perfect
    assignment exists, a lexicographic version (a large bonus on required slots) returns a
    partial matching, flagged by the caller.
    Returns (row labels, col labels, number of required slots left unfilled)."""
    from scipy.optimize import linear_sum_assignment
    ri = np.repeat(np.arange(nt), nc)
    cj = np.tile(np.arange(nc), nt)
    D = o.dist(ri, cj).reshape(nt, nc).T            # controls x treated
    ok = o.allowed(ri, cj).reshape(nt, nc).T if hasattr(o, "allowed") else np.isfinite(D)
    finite = np.isfinite(D) & ok
    s = float(np.abs(D[finite]).max()) if finite.any() else 1.0
    s = s if s > 0 else 1.0
    Dn = np.where(finite, D / s, np.inf)
    n_slot = nt * mxc
    n_left = nc - n_mc
    req = np.tile(np.arange(mxc) < mnc, nt)           # slot k of treated t is t * mxc + k
    ctrl = np.concatenate([np.repeat(Dn, mxc, axis=1), np.zeros((nc, n_left))], axis=1)
    n_fill = n_slot - n_mc
    if n_fill:
        fill = np.zeros((n_fill, n_slot + n_left))
        fill[:, :n_slot][:, req] = np.inf
        C = np.vstack([ctrl, fill])
    else:
        C = ctrl
    try:
        rows_c, slot = linear_sum_assignment(C)
        exact = np.isfinite(C[rows_c, slot]).all()
    except ValueError:                                 # no perfect assignment
        exact = False
    if exact:
        isc = rows_c < nc
        rows_c, slot = rows_c[isc], slot[isc]
    else:
        # lexicographic fallback: a bonus on required slots maximizes how many are filled
        Dm = np.where(finite, D / s, 0.0)
        big = (float(Dm[finite].sum()) + 1.0) * 4.0
        Dm = np.where(finite, Dm, big * 4.0)
        cols = [Dm - big if k < mnc else Dm for k in range(mxc)]
        C2 = np.concatenate([np.stack(cols, axis=2).reshape(nc, n_slot),
                             np.zeros((nc, n_left))], axis=1)
        rows_c, slot = linear_sum_assignment(C2)
    lr = -np.ones(nt, np.int64)
    lc = -np.ones(nc, np.int64)
    real = slot < n_slot
    tr = slot[real] // mxc
    good = finite[rows_c[real], tr]
    lc[rows_c[real][good]] = tr[good]
    lr[np.unique(tr[good])] = np.unique(tr[good])
    cnt = np.bincount(lc[lc >= 0], minlength=nt)
    short = max(int(np.maximum(mnc - cnt, 0).sum()), n_mc - int((lc >= 0).sum()), 0)
    return lr, lc, short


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
