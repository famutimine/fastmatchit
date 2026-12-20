"""Numba kernels for greedy nearest-neighbor matching.

Controls are kept sorted by (stratum, match variable). Two union-find "next eligible"
structures (one per direction) let a search skip already-used controls in near O(1),
so greedy matching without replacement is ~O(n log n) instead of O(n^2).

For 1-D distances (propensity score / user vector) the match variable *is* the distance,
so candidates arrive in increasing distance order. For multivariate (Mahalanobis-type)
distances the match variable is a 1-D projection whose difference lower-bounds the full
distance, which gives an exact branch-and-bound search (same idea as MatchIt's C++ code).
"""
from __future__ import annotations

import numpy as np
from numba import njit, prange

INF = np.inf


@njit(cache=True, inline="always")
def _find_r(R, p):
    # smallest eligible position >= p (R[n0] == n0 is the sentinel)
    root = p
    while R[root] != root:
        root = R[root]
    while R[p] != root:
        nxt = R[p]
        R[p] = root
        p = nxt
    return root


@njit(cache=True, inline="always")
def _find_l(L, p):
    # largest eligible position <= p; L is shifted by one (index q = p + 1, L[0] == 0 sentinel)
    q = p + 1
    root = q
    while L[root] != root:
        root = L[root]
    while L[q] != root:
        nxt = L[q]
        L[q] = root
        q = nxt
    return root - 1


@njit(cache=True, inline="always")
def _find_r_ro(R, p):
    while R[p] != p:
        p = R[p]
    return p


@njit(cache=True, inline="always")
def _find_l_ro(L, p):
    q = p + 1
    while L[q] != q:
        q = L[q]
    return q - 1


@njit(cache=True)
def _compress(R, L):
    n = R.shape[0]
    for p in range(n - 1, -1, -1):
        if R[p] != p:
            R[p] = R[R[p]] if R[p] < n else R[p]
    for q in range(L.shape[0]):
        if L[q] != q:
            L[q] = L[L[q]]


@njit(cache=True)
def init_uf(eligible_sorted):
    n0 = eligible_sorted.shape[0]
    R = np.empty(n0 + 1, np.int64)
    L = np.empty(n0 + 1, np.int64)
    R[n0] = n0
    L[0] = 0
    for p in range(n0):
        R[p] = p if eligible_sorted[p] else p + 1
        L[p + 1] = p + 1 if eligible_sorted[p] else p
    # full compression so read-only finds are O(1) initially
    for p in range(n0 - 1, -1, -1):
        if R[p] != p:
            R[p] = R[R[p]]
    for q in range(1, n0 + 1):
        if L[q] != q:
            L[q] = L[L[q]]
    return R, L


@njit(cache=True, inline="always")
def _remove(R, L, p):
    R[p] = p + 1
    L[p + 1] = p


@njit(cache=True)
def _lower_bound(keys, cs, lo, hi, x):
    # first position in [lo, hi) with keys[cs[pos]] >= x
    while lo < hi:
        mid = (lo + hi) >> 1
        if keys[cs[mid]] < x:
            lo = mid + 1
        else:
            hi = mid
    return lo


@njit(cache=True)
def _constraints_ok(i, c, A, C, cw, has_ps_cal, ps, ps_cal):
    for j in range(A.shape[1]):
        if A[i, j] == A[c, j]:
            return False
    for j in range(cw.shape[0]):
        dd = abs(C[i, j] - C[c, j])
        w = cw[j]
        if w >= 0:
            if dd > w:
                return False
        else:
            if dd <= -w:
                return False
    if has_ps_cal:
        dd = abs(ps[i] - ps[c])
        if ps_cal >= 0:
            if dd > ps_cal:
                return False
        else:
            if dd <= -ps_cal:
                return False
    return True


@njit(cache=True)
def find_best(i, k, readonly, mv, M, use_mah, scan_cal, anti_cal,
              A, C, cw, has_ps_cal, ps, ps_cal,
              strata, s_start, s_end, cs, R, L, mm_row, check_dup,
              out_idx, out_dist, gpos):
    """Up to k nearest eligible controls of unit i satisfying all constraints.

    1-D case: candidates come in increasing distance; first found wins ties.
    Multivariate case: R MatchIt's scan (alternating by sorted position on the match
    variable, branch-and-bound on |d mv|, later-found wins ties).
    Returns the count; results sorted by distance in out_idx/out_dist.
    """
    s = strata[i]
    lo_b = s_start[s]
    hi_b = s_end[s]
    if hi_b <= lo_b:
        return 0
    x = mv[i]
    p = _lower_bound(mv, cs, lo_b, hi_b, x)
    # with ties in mv, R's order places units by index; position i among ties
    gi_ = gpos[i]
    while p > lo_b and mv[cs[p - 1]] == x and gpos[cs[p - 1]] > gi_:
        p -= 1
    while p < hi_b and mv[cs[p]] == x and gpos[cs[p]] < gi_:
        p += 1
    if readonly:
        left = _find_l_ro(L, p - 1)
        right = _find_r_ro(R, p)
    else:
        left = _find_l(L, p - 1)
        right = _find_r(R, p)
    l_stop = False
    r_stop = False
    cnt = 0
    kth = INF
    p_dim = M.shape[1]
    while True:
        if left < lo_b:
            l_stop = True
        if right >= hi_b:
            r_stop = True
        if l_stop and r_stop:
            break
        if use_mah:
            if l_stop:
                go_left = False
            elif r_stop:
                go_left = True
            else:
                go_left = (gpos[i] - gpos[cs[left]]) <= (gpos[cs[right]] - gpos[i])
        else:
            dl = x - mv[cs[left]] if not l_stop else INF
            dr = mv[cs[right]] - x if not r_stop else INF
            if dl < dr:
                go_left = True
            elif dl > dr:
                go_left = False
            else:
                # equal distances: R's scan alternates single steps through all units in
                # sorted order, so the side whose candidate is fewer positions away is
                # found first and wins the tie (left on equal positions)
                go_left = (gpos[i] - gpos[cs[left]]) <= (gpos[cs[right]] - gpos[i])
        if go_left:
            c = cs[left]
            dmv = x - mv[c]
            if readonly:
                left = _find_l_ro(L, left - 1)
            else:
                left = _find_l(L, left - 1)
        else:
            c = cs[right]
            dmv = mv[c] - x
            if readonly:
                right = _find_r_ro(R, right + 1)
            else:
                right = _find_r(R, right + 1)
        if use_mah:
            if dmv > scan_cal or (cnt == k and dmv > kth):
                if go_left:
                    l_stop = True
                else:
                    r_stop = True
                continue
        else:
            if dmv > scan_cal:
                break
            if cnt == k and dmv > kth:
                break
            if anti_cal >= 0.0 and dmv <= anti_cal:
                continue
        if check_dup:
            dup = False
            for jj in range(mm_row.shape[0]):
                if mm_row[jj] == c:
                    dup = True
                    break
            if dup:
                continue
        if not _constraints_ok(i, c, A, C, cw, has_ps_cal, ps, ps_cal):
            continue
        if use_mah:
            ss = 0.0
            for jj in range(p_dim):
                t = M[i, jj] - M[c, jj]
                ss += t * t
            full = np.sqrt(ss)
            if not np.isfinite(full):
                continue
            # later-found wins ties (lower_bound insertion)
            if cnt == k:
                if full > kth:
                    continue
                cnt -= 1
            pos = cnt
            while pos > 0 and out_dist[pos - 1] >= full:
                out_dist[pos] = out_dist[pos - 1]
                out_idx[pos] = out_idx[pos - 1]
                pos -= 1
            out_dist[pos] = full
            out_idx[pos] = c
            cnt += 1
            if cnt == k:
                kth = out_dist[k - 1]
        else:
            full = dmv
            if cnt < k:
                pos = cnt
                while pos > 0 and out_dist[pos - 1] > full:
                    out_dist[pos] = out_dist[pos - 1]
                    out_idx[pos] = out_idx[pos - 1]
                    pos -= 1
                out_dist[pos] = full
                out_idx[pos] = c
                cnt += 1
                if cnt == k:
                    kth = out_dist[k - 1]
    return cnt


@njit(cache=True)
def _mark(u, eligible, tm, allowed, is_ctrl, cpos, R, L, n_elig_ctrl):
    if not eligible[u]:
        return n_elig_ctrl
    tm[u] += 1
    if tm[u] >= allowed[u]:
        eligible[u] = False
        if is_ctrl[u]:
            _remove(R, L, cpos[u])
            n_elig_ctrl -= 1
    return n_elig_ctrl


@njit(cache=True)
def nn_greedy(focal_idx, ord_, ratio, eligible, allowed, is_ctrl, cpos,
              mv, M, use_mah, scan_cal, anti_cal, A, C, cw, has_ps_cal, ps, ps_cal,
              strata, s_start, s_end, cs, R, L,
              use_uid, uid, uid_start, uid_members, maxr, gpos):
    """Greedy matching with limited reuse (without replacement when reuse_max == 1)."""
    nf = focal_idx.shape[0]
    mm = -np.ones((nf, maxr), np.int64)
    filled = np.zeros(nf, np.int64)
    tm = np.zeros(eligible.shape[0], np.int64)
    out_idx = np.empty(1, np.int64)
    out_dist = np.empty(1, np.float64)
    n_elig_ctrl = 0
    for u in range(eligible.shape[0]):
        if is_ctrl[u] and eligible[u]:
            n_elig_ctrl += 1
    stop = False
    for r in range(1, maxr + 1):
        if stop:
            break
        for oi in range(ord_.shape[0]):
            t = ord_[oi]
            if ratio[t] < r:
                continue
            if n_elig_ctrl <= 0:
                stop = True
                break
            i = focal_idx[t]
            if not eligible[i]:
                continue
            cnt = find_best(i, 1, False, mv, M, use_mah, scan_cal, anti_cal, A, C, cw,
                            has_ps_cal, ps, ps_cal, strata, s_start, s_end, cs, R, L,
                            mm[t], r > 1, out_idx, out_dist, gpos)
            if cnt == 0:
                if r == 1:
                    eligible[i] = False
                continue
            c = out_idx[0]
            mm[t, filled[t]] = c
            filled[t] += 1
            if use_uid:
                for g in (uid[c], uid[i]):
                    for q in range(uid_start[g], uid_start[g + 1]):
                        n_elig_ctrl = _mark(uid_members[q], eligible, tm, allowed, is_ctrl,
                                            cpos, R, L, n_elig_ctrl)
            else:
                n_elig_ctrl = _mark(c, eligible, tm, allowed, is_ctrl, cpos, R, L, n_elig_ctrl)
                n_elig_ctrl = _mark(i, eligible, tm, allowed, is_ctrl, cpos, R, L, n_elig_ctrl)
    return mm


@njit(cache=True, parallel=True)
def nn_replace(focal_idx, ratio, eligible, mv, M, use_mah, scan_cal, anti_cal,
               A, C, cw, has_ps_cal, ps, ps_cal, strata, s_start, s_end, cs, R, L, maxr, gpos):
    """Matching with unlimited replacement: every focal unit independently (parallel)."""
    nf = focal_idx.shape[0]
    mm = -np.ones((nf, maxr), np.int64)
    dummy = -np.ones(1, np.int64)
    for t in prange(nf):
        i = focal_idx[t]
        if not eligible[i]:
            continue
        k = ratio[t]
        out_idx = np.empty(k, np.int64)
        out_dist = np.empty(k, np.float64)
        cnt = find_best(i, k, True, mv, M, use_mah, scan_cal, anti_cal, A, C, cw,
                        has_ps_cal, ps, ps_cal, strata, s_start, s_end, cs, R, L,
                        dummy, False, out_idx, out_dist, gpos)
        for j in range(cnt):
            mm[t, j] = out_idx[j]
    return mm


# ----------------------------------------------------------------- closest / farthest first

@njit(cache=True, inline="always")
def _less(hk, hp, a, b):
    if hk[a] < hk[b]:
        return True
    if hk[a] > hk[b]:
        return False
    return hp[a] < hp[b]


@njit(cache=True)
def _swap(hk, hp, hv, a, b):
    hk[a], hk[b] = hk[b], hk[a]
    hp[a], hp[b] = hp[b], hp[a]
    hv[a], hv[b] = hv[b], hv[a]


@njit(cache=True)
def _heap_push(hk, hp, hv, size, key, pri, val):
    pos = size
    hk[pos] = key
    hp[pos] = pri
    hv[pos] = val
    while pos > 0:
        par = (pos - 1) >> 1
        if _less(hk, hp, pos, par):
            _swap(hk, hp, hv, pos, par)
            pos = par
        else:
            break
    return size + 1


@njit(cache=True)
def _heap_pop(hk, hp, hv, size):
    val = hv[0]
    size -= 1
    hk[0] = hk[size]
    hp[0] = hp[size]
    hv[0] = hv[size]
    pos = 0
    while True:
        l = 2 * pos + 1
        r = l + 1
        m = pos
        if l < size and _less(hk, hp, l, m):
            m = l
        if r < size and _less(hk, hp, r, m):
            m = r
        if m == pos:
            break
        _swap(hk, hp, hv, m, pos)
        pos = m
    return val, size


@njit(cache=True)
def nn_closest(focal_idx, ratio, eligible, allowed, is_ctrl, cpos, closest,
               mv, M, use_mah, scan_cal, anti_cal, A, C, cw, has_ps_cal, ps, ps_cal,
               strata, s_start, s_end, cs, R, L, use_uid, uid, uid_start, uid_members, maxr, gpos):
    """Match pairs in order of (smallest|largest) distance, as m.order = 'closest'/'farthest'.

    Ties follow R: initial ties by data order; a re-queued unit goes before equal keys
    ('closest') or after them ('farthest').
    """
    nf = focal_idx.shape[0]
    mm = -np.ones((nf, maxr), np.int64)
    filled = np.zeros(nf, np.int64)
    tm = np.zeros(eligible.shape[0], np.int64)
    out_idx = np.empty(1, np.int64)
    out_dist = np.empty(1, np.float64)
    cand = -np.ones(nf, np.int64)
    hk = np.empty(nf + 1, np.float64)
    hp = np.empty(nf + 1, np.int64)
    hv = np.empty(nf + 1, np.int64)
    sign = 1.0 if closest else -1.0
    n_elig_ctrl = 0
    for u in range(eligible.shape[0]):
        if is_ctrl[u] and eligible[u]:
            n_elig_ctrl += 1
    for r in range(1, maxr + 1):
        size = 0
        counter = 0
        for t in range(nf):
            i = focal_idx[t]
            if not eligible[i] or ratio[t] < r:
                continue
            cnt = find_best(i, 1, False, mv, M, use_mah, scan_cal, anti_cal, A, C, cw,
                            has_ps_cal, ps, ps_cal, strata, s_start, s_end, cs, R, L,
                            mm[t], r > 1, out_idx, out_dist, gpos)
            if cnt == 0:
                eligible[i] = False
                continue
            cand[t] = out_idx[0]
            size = _heap_push(hk, hp, hv, size, sign * out_dist[0], t, t)
        while size > 0 and n_elig_ctrl > 0:
            t, size = _heap_pop(hk, hp, hv, size)
            i = focal_idx[t]
            if not eligible[i]:
                continue
            c = cand[t]
            if not eligible[c]:
                cnt = find_best(i, 1, False, mv, M, use_mah, scan_cal, anti_cal, A, C, cw,
                                has_ps_cal, ps, ps_cal, strata, s_start, s_end, cs, R, L,
                                mm[t], r > 1, out_idx, out_dist, gpos)
                if cnt == 0:
                    eligible[i] = False
                    continue
                cand[t] = out_idx[0]
                counter += 1
                pri = -counter if closest else nf + counter
                size = _heap_push(hk, hp, hv, size, sign * out_dist[0], pri, t)
                continue
            mm[t, filled[t]] = c
            filled[t] += 1
            if use_uid:
                for g in (uid[c], uid[i]):
                    for q in range(uid_start[g], uid_start[g + 1]):
                        n_elig_ctrl = _mark(uid_members[q], eligible, tm, allowed, is_ctrl,
                                            cpos, R, L, n_elig_ctrl)
            else:
                n_elig_ctrl = _mark(c, eligible, tm, allowed, is_ctrl, cpos, R, L, n_elig_ctrl)
                n_elig_ctrl = _mark(i, eligible, tm, allowed, is_ctrl, cpos, R, L, n_elig_ctrl)
    return mm


# ----------------------------------------------------------------- user distance matrix

@njit(cache=True)
def nn_distmat(focal_idx, ord_, ratio, eligible, allowed, is_ctrl, Dm, frow, ccol,
               cal, A, C, cw, strata, s_start, s_end, cs, reuse_unlimited, maxr):
    nf = focal_idx.shape[0]
    mm = -np.ones((nf, maxr), np.int64)
    filled = np.zeros(nf, np.int64)
    tm = np.zeros(eligible.shape[0], np.int64)
    has_cal = not np.isnan(cal)
    dummy_ps = np.zeros(1)
    rounds = 1 if reuse_unlimited else maxr
    for r in range(1, rounds + 1):
        for oi in range(ord_.shape[0]):
            t = ord_[oi]
            if ratio[t] < r:
                continue
            i = focal_idx[t]
            if not eligible[i]:
                continue
            k = ratio[t] if reuse_unlimited else 1
            bi = -np.ones(k, np.int64)
            bd = np.full(k, INF)
            cnt = 0
            s = strata[i]
            for p in range(s_start[s], s_end[s]):
                c = cs[p]
                if not eligible[c]:
                    continue
                dd = Dm[frow[i], ccol[c]]
                if not np.isfinite(dd):
                    continue
                if has_cal:
                    if cal >= 0 and dd > cal:
                        continue
                    if cal < 0 and dd <= -cal:
                        continue
                dup = False
                for jj in range(filled[t]):
                    if mm[t, jj] == c:
                        dup = True
                if dup:
                    continue
                if not _constraints_ok(i, c, A, C, cw, False, dummy_ps, 0.0):
                    continue
                if cnt < k or dd < bd[k - 1]:
                    pos = cnt if cnt < k else k - 1
                    while pos > 0 and bd[pos - 1] > dd:
                        bd[pos] = bd[pos - 1]
                        bi[pos] = bi[pos - 1]
                        pos -= 1
                    bd[pos] = dd
                    bi[pos] = c
                    if cnt < k:
                        cnt += 1
            if cnt == 0:
                if r == 1:
                    eligible[i] = False
                continue
            for j in range(cnt):
                c = bi[j]
                mm[t, filled[t]] = c
                filled[t] += 1
                if not reuse_unlimited:
                    tm[c] += 1
                    if tm[c] >= allowed[c]:
                        eligible[c] = False
    return mm


# ----------------------------------------------------------------- KD-tree assisted greedy (large n)

@njit(cache=True)
def kd_choose(i, t, cands, M, gpos, eligible, mm, filled, A, C, cw):
    """Winner among a candidate list under the scan path's total order: smallest distance
    (computed exactly as in find_best), then the largest gap in R's scan positions, then the
    right-hand side. Returns (winner or -1, its distance, distance of the last listed
    candidate) so the caller can tell whether ties may continue past the list."""
    dummy_ps = np.zeros(1)
    best = -1
    bd = INF
    bgap = -1
    bright = False
    last = -INF
    p_dim = M.shape[1]
    for k in range(cands.shape[0]):
        c = cands[k]
        if c < 0:
            break
        ss = 0.0
        for jj in range(p_dim):
            z = M[i, jj] - M[c, jj]
            ss += z * z
        d = np.sqrt(ss)
        last = d
        if not eligible[c]:
            continue
        dup = False
        for jj in range(filled[t]):
            if mm[t, jj] == c:
                dup = True
                break
        if dup:
            continue
        if not _constraints_ok(i, c, A, C, cw, False, dummy_ps, 0.0):
            continue
        g = gpos[c] - gpos[i]
        right = g > 0
        gap = g if g > 0 else -g
        if d < bd or (d == bd and (gap > bgap or (gap == bgap and right and not bright))):
            best = c
            bd = d
            bgap = gap
            bright = right
    return best, bd, last


@njit(cache=True)
def kd_commit(t, i, found, mm, filled, tm, allowed, eligible, n_elig):
    mm[t, filled[t]] = found
    filled[t] += 1
    tm[found] += 1
    if tm[found] >= allowed[found]:
        eligible[found] = False
        n_elig -= 1
    tm[i] += 1
    if tm[i] >= allowed[i]:
        eligible[i] = False
    return n_elig


@njit(cache=True)
def kd_resolve(start, end, ord_, focal_idx, ratio, r, cand, complete, eligible, tm, allowed,
               is_ctrl, mm, filled, A, C, cw, n_elig, M, gpos):
    """Walk focal units ord_[start:end] (round r); each takes its nearest still-eligible
    candidate, ties resolved by kd_choose. Returns (position reached, n_elig). Stops early
    when a unit's list is exhausted, or when ties may extend past an incomplete list, so the
    caller re-queries that unit deeper."""
    for p in range(start, end):
        if n_elig <= 0:
            return end, n_elig
        t = ord_[p]
        i = focal_idx[t]
        if ratio[t] < r or not eligible[i]:
            continue
        row = p - start
        found, bd, last = kd_choose(i, t, cand[row], M, gpos, eligible, mm, filled, A, C, cw)
        if not complete[row] and (found < 0 or last <= bd):
            return p, n_elig
        if found < 0:
            if r == 1:
                eligible[i] = False
            continue
        n_elig = kd_commit(t, i, found, mm, filled, tm, allowed, eligible, n_elig)
    return end, n_elig
