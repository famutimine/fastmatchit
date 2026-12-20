"""Nearest-neighbor matching driver (method = 'nearest')."""
from __future__ import annotations

from ._threads import workers as _workers
import warnings
import numpy as np

from . import _nn_kernels as K
from ._nn_kernels import kd_resolve as K_resolve, kd_choose as _kd_choose, kd_commit as _kd_commit
from ._weights import weights_from_mm, weights_from_subclass, subclass_from_mm

INT_MAX = 2 ** 31 - 1
KD_THRESHOLD = 2e8  # focal x control pairs above which multivariate NN uses KD-trees


def _empty_constraints(n):
    return (np.zeros((n, 0), np.int64), np.zeros((n, 0), np.float64), np.zeros(0, np.float64))


def build_structure(t01, mv, strata, eligible):
    """Sorted control index + union-find arrays."""
    n = len(t01)
    controls = np.nonzero(t01 == 0)[0]
    order = np.lexsort((mv[controls], strata[controls]))
    cs = controls[order].astype(np.int64)
    S = int(strata.max()) + 1 if n else 1
    sc = strata[cs]
    s_start = np.searchsorted(sc, np.arange(S), side="left").astype(np.int64)
    s_end = np.searchsorted(sc, np.arange(S), side="right").astype(np.int64)
    cpos = -np.ones(n, np.int64)
    cpos[cs] = np.arange(len(cs))
    R, L = K.init_uf(eligible[cs].copy())
    return cs, s_start, s_end, cpos, R, L


def _match_var(M, cov_mat, cov_w):
    """R's find_match_var(): a Mahalanobis column, or one that a caliper covariate is an
    affine function of (then the caliper bounds the scan)."""
    if cov_mat is not None and cov_w is not None:
        for j in range(M.shape[1]):
            for c in range(cov_mat.shape[1]):
                if cov_w[c] < 0:
                    continue
                x, y = cov_mat[:, c], M[:, j]
                A = np.column_stack([np.ones(len(x)), x])
                coef, *_ = np.linalg.lstsq(A, y, rcond=None)
                if abs(coef[1]) <= 1e-10:
                    continue
                if np.max(np.abs(A @ coef - y)) <= 1e-8 * (np.max(np.abs(y)) + 1):
                    return M[:, j].copy(), float(cov_w[c] * abs(coef[1]))
    return M[:, 0].copy(), np.inf


def principal_axis(M, keep):
    Z = M[keep]
    mu = Z.mean(0)
    C = np.cov((Z - mu).T) if Z.shape[1] > 1 else np.array([[1.0]])
    C = np.atleast_2d(C)
    w, V = np.linalg.eigh(C)
    v = V[:, -1]
    return M @ v


def nn_match(t01, eligible, ratio, reuse_max, m_order, *, distance=None, mahcovs=None,
             distance_mat=None, strata=None, ps_caliper=None, cov_cal_mat=None,
             cov_cal_w=None, antiexact=None, unit_id=None, rng=None, ord_=None):
    """Core greedy NN matching on recoded treatment (focal == 1).

    Returns (mm, focal_idx) with mm[r, j] = matched control index (or -1).
    """
    n = len(t01)
    t01 = np.asarray(t01, np.int8)
    eligible = np.asarray(eligible, bool).copy()
    focal_idx = np.nonzero(t01 == 1)[0].astype(np.int64)
    nf = len(focal_idx)
    ratio = np.asarray(ratio, np.int64)
    maxr = int(ratio.max()) if nf else 1
    strata = np.zeros(n, np.int64) if strata is None else np.asarray(strata, np.int64)
    A, C, cw = _empty_constraints(n)
    if antiexact is not None and antiexact.shape[1] > 0:
        A = np.ascontiguousarray(antiexact, np.int64)
    if cov_cal_mat is not None and len(cov_cal_w):
        C = np.ascontiguousarray(cov_cal_mat, np.float64)
        cw = np.asarray(cov_cal_w, np.float64)
    is_ctrl = (t01 == 0)
    allowed = np.full(n, reuse_max, np.int64)
    allowed[focal_idx] = ratio
    reuse_unlimited = reuse_max >= nf and unit_id is None

    # processing order
    if m_order in ("closest", "farthest"):
        ord_ = None
    elif ord_ is None:
        ord_ = nn_order(m_order, t01, distance, ~eligible, rng)

    if distance_mat is not None:
        Dm = np.asarray(distance_mat, float)
        frow = -np.ones(n, np.int64)
        frow[focal_idx] = np.arange(nf)
        ctrl = np.nonzero(is_ctrl)[0]
        ccol = -np.ones(n, np.int64)
        ccol[ctrl] = np.arange(len(ctrl))
        order = np.argsort(strata[ctrl], kind="stable")
        cs = ctrl[order].astype(np.int64)
        S = int(strata.max()) + 1
        sc = strata[cs]
        s_start = np.searchsorted(sc, np.arange(S), "left").astype(np.int64)
        s_end = np.searchsorted(sc, np.arange(S), "right").astype(np.int64)
        cal = np.nan if ps_caliper is None else float(ps_caliper)
        if ord_ is None:
            ord_ = np.arange(nf, dtype=np.int64)
        mm = K.nn_distmat(focal_idx, np.asarray(ord_, np.int64), ratio, eligible, allowed,
                          is_ctrl, Dm, frow, ccol, cal, A, C, cw, strata, s_start, s_end, cs,
                          reuse_unlimited, maxr)
        return mm, focal_idx

    use_mah = mahcovs is not None
    if (use_mah and m_order not in ("closest", "farthest") and unit_id is None
            and not reuse_unlimited and (ps_caliper is None)
            and float(nf) * float((t01 == 0).sum()) > KD_THRESHOLD and mahcovs.shape[1] <= 30):
        Mk = np.ascontiguousarray(mahcovs, np.float64)
        mvk, _ = _match_var(Mk, cov_cal_mat, cov_cal_w)
        gk = np.lexsort((mvk, strata))
        gposk = np.empty(n, np.int64)
        gposk[gk] = np.arange(n)
        return nn_match_kdtree(t01, eligible, ratio, reuse_max, ord_, Mk, strata, A, C, cw,
                               gpos=gposk)
    ps = np.zeros(n) if distance is None else np.asarray(distance, float)
    has_ps_cal = False
    ps_cal = 0.0
    anti_cal = -1.0
    scan_cal = np.inf
    if use_mah:
        M = np.ascontiguousarray(mahcovs, np.float64)
        if ps_caliper is not None and distance is not None:
            has_ps_cal = True
            ps_cal = float(ps_caliper)
        mv, scan_cal = _match_var(M, cov_cal_mat, cov_cal_w)
    else:
        M = np.zeros((1, 1))
        mv = ps.copy()
        if ps_caliper is not None:
            if ps_caliper >= 0:
                scan_cal = float(ps_caliper)
            else:
                anti_cal = -float(ps_caliper)
    mv = np.ascontiguousarray(mv, np.float64)
    cs, s_start, s_end, cpos, R, L = build_structure(t01, mv, strata, eligible)
    # R's scan positions: order of all units by (stratum if local, match variable)
    loc = strata if (use_mah and unit_id is None) else np.zeros(n, np.int64)
    go = np.lexsort((mv, loc))
    gpos = np.empty(n, np.int64)
    gpos[go] = np.arange(n)

    if unit_id is not None:
        uid = np.asarray(unit_id, np.int64)
        order = np.argsort(uid, kind="stable")
        uid_members = order.astype(np.int64)
        G = int(uid.max()) + 1
        uid_start = np.searchsorted(uid[order], np.arange(G + 1)).astype(np.int64)
        use_uid = True
    else:
        uid = np.zeros(1, np.int64)
        uid_start = np.zeros(2, np.int64)
        uid_members = np.zeros(1, np.int64)
        use_uid = False

    if m_order in ("closest", "farthest"):
        mm = K.nn_closest(focal_idx, ratio, eligible, allowed, is_ctrl, cpos,
                          m_order == "closest", mv, M, use_mah, scan_cal, anti_cal, A, C, cw,
                          has_ps_cal, ps, ps_cal, strata, s_start, s_end, cs, R, L,
                          use_uid, uid, uid_start, uid_members, maxr, gpos)
    elif reuse_unlimited:
        mm = K.nn_replace(focal_idx, ratio, eligible, mv, M, use_mah, scan_cal, anti_cal,
                          A, C, cw, has_ps_cal, ps, ps_cal, strata, s_start, s_end, cs, R, L,
                          maxr, gpos)
    else:
        mm = K.nn_greedy(focal_idx, np.asarray(ord_, np.int64), ratio, eligible, allowed,
                         is_ctrl, cpos, mv, M, use_mah, scan_cal, anti_cal, A, C, cw,
                         has_ps_cal, ps, ps_cal, strata, s_start, s_end, cs, R, L,
                         use_uid, uid, uid_start, uid_members, maxr, gpos)
    return mm, focal_idx


def nn_match_kdtree(t01, eligible, ratio, reuse_max, ord_, M, strata, A, C, cw, window=65536,
                    gpos=None):
    """Greedy NN matching (multivariate) accelerated with KD-trees; exact greedy semantics
    (each focal unit, in order, takes its nearest still-available control).

    Candidate lists (k nearest) are fetched for a window of upcoming units in one parallel
    query; a compiled resolver walks the window. When a unit's list is exhausted only that
    unit is re-queried (deeper); the tree is rebuilt on the remaining controls as they are
    used up, so queries stay cheap.
    """
    from scipy.spatial import cKDTree
    n = len(t01)
    focal_idx = np.nonzero(t01 == 1)[0].astype(np.int64)
    nf = len(focal_idx)
    maxr = int(ratio.max()) if nf else 1
    mm = -np.ones((nf, maxr), np.int64)
    filled = np.zeros(nf, np.int64)
    tm = np.zeros(n, np.int64)
    allowed = np.full(n, reuse_max, np.int64)
    allowed[focal_idx] = ratio
    is_ctrl = t01 == 0
    eligible = eligible.copy()
    ord_ = np.asarray(ord_, np.int64)
    fstrata = strata[focal_idx]
    K = 16
    for s in np.unique(strata[eligible]):
        ctrl_s = np.nonzero(is_ctrl & (strata == s))[0]
        if not len(ctrl_s):
            continue
        ord_s = ord_[fstrata[ord_] == s]
        if not len(ord_s):
            continue
        for r in range(1, maxr + 1):
            avail = ctrl_s[eligible[ctrl_s]]
            n_elig = len(avail)
            if n_elig == 0:
                break
            tree = cKDTree(M[avail])
            n_tree = len(avail)
            pos = 0
            while pos < len(ord_s) and n_elig > 0:
                end = min(len(ord_s), pos + window)
                rows = focal_idx[ord_s[pos:end]]
                k = min(K, n_tree)
                _, ii = tree.query(M[rows], k=k, workers=_workers())
                ii = np.asarray(ii).reshape(len(rows), -1)
                cand = np.where(ii < n_tree, avail[np.clip(ii, 0, n_tree - 1)], -1).astype(np.int64)
                complete = np.full(len(rows), k >= n_tree)
                while pos < end and n_elig > 0:
                    new_pos, n_elig = K_resolve(pos, end, ord_s, focal_idx, ratio, r,
                                                cand[pos - (end - len(rows)):], complete[pos - (end - len(rows)):],
                                                eligible, tm, allowed, is_ctrl, mm, filled, A, C, cw, n_elig,
                                                M, gpos)
                    pos = new_pos
                    if pos >= end:
                        break
                    # unit at `pos` exhausted its list (or ties may continue past it):
                    # rebuild if many controls were used, then resolve this unit with a
                    # list deep enough to hold every candidate tied with the winner
                    if n_elig < 0.75 * n_tree:
                        avail = ctrl_s[eligible[ctrl_s]]
                        tree = cKDTree(M[avail])
                        n_tree = len(avail)
                        break  # re-query the window from `pos` with the fresh tree
                    t = ord_s[pos]
                    i = focal_idx[t]
                    kk = min(n_tree, 4 * k)
                    while True:
                        _, jj = tree.query(M[i], k=kk, workers=1)
                        jj = np.atleast_1d(jj)
                        jj = jj[jj < n_tree]
                        cu = avail[jj].astype(np.int64)
                        found, bd, last = _kd_choose(i, t, cu, M, gpos, eligible, mm, filled, A, C, cw)
                        if kk >= n_tree or (found >= 0 and last > bd):
                            break
                        kk = min(n_tree, kk * 4)
                    if found >= 0:
                        n_elig = _kd_commit(t, i, found, mm, filled, tm, allowed, eligible, n_elig)
                    elif r == 1:
                        eligible[i] = False
                    pos += 1
    return mm, focal_idx


def nn_order(m_order, t01, distance, discarded, rng=None):
    """Processing order (positions within the focal list), like MatchIt's nn_ord()."""
    fmask = t01 == 1
    if m_order == "largest":
        return np.argsort(-distance[fmask], kind="stable").astype(np.int64)
    if m_order == "smallest":
        return np.argsort(distance[fmask], kind="stable").astype(np.int64)
    if m_order == "random":
        rng = rng or np.random.default_rng()
        idx = np.nonzero(~discarded[fmask])[0]
        return rng.permutation(idx).astype(np.int64)
    if m_order == "data":
        return np.nonzero(~discarded[fmask])[0].astype(np.int64)
    raise ValueError(f"unknown m_order '{m_order}'")


def variable_ratio(distance, t01, ratio, min_controls, max_controls):
    n1 = int((t01 == 1).sum())
    m = round(ratio * n1)
    kmax = int(np.floor((m - min_controls * (n1 - 1)) / (max_controls - min_controls)))
    kmin = n1 - kmax - 1
    kmed = m - (min_controls * kmin + max_controls * kmax)
    ratio0 = np.r_[np.full(kmin, min_controls), kmed, np.full(kmax, max_controls)].astype(np.int64)
    while (ratio0 == 0).any():
        ind = int(np.nonzero(ratio0 == 0)[0][0])
        ratio0[ind] = 1
        if ind == len(ratio0) - 1:
            break
        ratio0[ind + 1] -= 1
    d1 = distance[t01 == 1]
    dec = d1.mean() > distance[t01 != 1].mean()
    o = np.argsort(-d1 if dec else d1, kind="stable")
    out = np.empty(n1, np.int64)
    out[o] = ratio0
    return out


def matchit2nearest(ctx):
    est = ctx.estimand
    if est not in ("ATT", "ATC"):
        raise ValueError("estimand must be 'ATT' or 'ATC' for method = 'nearest'")
    focal = 0 if est == "ATC" else 1
    t01 = (ctx.treat == focal).astype(np.int8)
    n = len(t01)
    n1 = int(t01.sum())
    n0 = n - n1
    discarded = ctx.discarded.copy()
    distance = ctx.distance
    mahcovs = ctx.mahcovs
    dmat = ctx.distance_mat
    if dmat is not None and focal == 0:
        dmat = dmat.T
    reuse_max = ctx.reuse_max
    ratio = ctx.ratio
    tc = ("control", "treated") if focal == 0 else ("treated", "control")

    # exact strata (+ discard units in strata lacking one group)
    strata = None
    if ctx.exact is not None:
        ex = ctx.exact
        cc = np.intersect1d(ex[t01 == 1], ex[t01 == 0])
        if len(cc) == 0:
            raise ValueError("no matches were found")
        discarded = discarded | ~np.isin(ex, cc)
        strata = ex
        if reuse_max < n1:
            S = int(ex.max()) + 1
            n0e = np.bincount(ex[t01 == 0], minlength=S).astype(float)
            n1e = np.bincount(ex[t01 == 1], minlength=S).astype(float)
            with np.errstate(divide="ignore", invalid="ignore"):
                er = reuse_max * n0e / n1e
            er = er[n1e > 0]
            if (er < 1).any():
                warnings.warn(f"fewer {tc[1]} units than {tc[0]} units in some `exact` strata; "
                              f"not all {tc[0]} units will get a match", UserWarning)
            if ratio > 1 and (er < ratio).any():
                warnings.warn(f"not all {tc[0]} units will get {ratio} matches", UserWarning)
    elif reuse_max < n1:
        er = reuse_max * n0 / n1
        if er < 1:
            warnings.warn(f"fewer {tc[1]} units than {tc[0]} units; not all {tc[0]} units will get a match",
                          UserWarning)
        elif er < ratio:
            if ctx.max_controls is None:
                warnings.warn(f"not all {tc[0]} units will get {ratio} matches", UserWarning)
            else:
                warnings.warn(f"not enough {tc[1]} units for an average of {ratio} matches per "
                              f"{tc[0]} unit", UserWarning)

    if ctx.max_controls is not None:
        if distance is None:
            raise ValueError("`distance` must be a propensity score or vector for variable ratio matching")
        ratio_vec = variable_ratio(distance, t01, ratio, ctx.min_controls, ctx.max_controls)
    else:
        ratio_vec = np.full(n1, int(ratio), np.int64)

    m_order = ctx.m_order
    if distance is None:
        m_order = m_order or "data"
        if m_order not in ("data", "random", "closest", "farthest"):
            raise ValueError("m_order must be 'data', 'random', 'closest' or 'farthest' without a propensity score")
    elif m_order is None:
        m_order = "smallest" if est == "ATC" else "largest"
    if reuse_max >= n1 and m_order not in ("closest", "farthest"):
        m_order = "data"

    # caliper split
    ps_cal = ctx.caliper.get("", None) if ctx.caliper else None
    cov_names = [k for k in (ctx.caliper or {}) if k != ""]
    cov_mat = ctx.caliper_covs[cov_names].values if cov_names else None
    cov_w = np.array([ctx.caliper[k] for k in cov_names]) if cov_names else None

    # a single Mahalanobis covariate with no distance caliper is just a 1-D distance
    if mahcovs is not None and ctx.is_full_mahalanobis and distance is None and ps_cal is None \
            and mahcovs.shape[1] == 1:
        distance = mahcovs[:, 0]
        mahcovs = None

    unit_id = ctx.unit_id if (ctx.unit_id is not None and reuse_max < n1) else None
    mm, focal_idx = nn_match(t01, ~discarded, ratio_vec, reuse_max, m_order,
                             distance=distance, mahcovs=mahcovs, distance_mat=dmat,
                             strata=strata, ps_caliper=ps_cal, cov_cal_mat=cov_mat,
                             cov_cal_w=cov_w, antiexact=ctx.antiexact, unit_id=unit_id,
                             rng=ctx.rng)
    if reuse_max > 1:
        sub = None
        w = weights_from_mm(mm, focal_idx, t01)
    else:
        sub = subclass_from_mm(mm, focal_idx, n)
        w = weights_from_subclass(sub, t01, "ATT")
    return dict(match_matrix=mm, focal_idx=focal_idx, subclass=sub, weights=w)
