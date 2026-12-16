"""Sparse rectangular assignment (shortest augmenting path, Jonker-Volgenant style).

Every row must be assigned to a distinct column; columns may stay free. Works on a
sparse (CSR) cost graph and returns dual potentials (u, v) with
    c[i, j] - u[i] - v[j] >= 0  for every edge,   == 0 on assigned edges,   v <= 0,
which lets callers *prove* optimality over the full (implicit, dense) problem by
checking reduced costs of edges that were not included in the sparse graph.
"""
from __future__ import annotations

import numpy as np
from numba import njit

INF = np.inf


@njit(cache=True)
def _hpush(hk, hv, size, key, val):
    pos = size
    hk[pos] = key
    hv[pos] = val
    while pos > 0:
        par = (pos - 1) >> 1
        if hk[par] > hk[pos]:
            hk[par], hk[pos] = hk[pos], hk[par]
            hv[par], hv[pos] = hv[pos], hv[par]
            pos = par
        else:
            break
    return size + 1


@njit(cache=True)
def _hpop(hk, hv, size):
    key = hk[0]
    val = hv[0]
    size -= 1
    hk[0] = hk[size]
    hv[0] = hv[size]
    pos = 0
    while True:
        l = 2 * pos + 1
        r = l + 1
        m = pos
        if l < size and hk[l] < hk[m]:
            m = l
        if r < size and hk[r] < hk[m]:
            m = r
        if m == pos:
            break
        hk[m], hk[pos] = hk[pos], hk[m]
        hv[m], hv[pos] = hv[pos], hv[m]
        pos = m
    return key, val, size


@njit(cache=True)
def sap_sparse(nr, nc, indptr, indices, costs, u, v, col4row, row4col, rows_todo):
    """Assign rows in `rows_todo` (others may already be assigned, warm start).

    Returns an array of rows that could not be assigned (no augmenting path).
    """
    nnz = indices.shape[0]
    shortest = np.full(nc, INF)
    path = -np.ones(nc, np.int64)
    scanned = np.zeros(nc, np.bool_)
    touched = np.empty(nc, np.int64)
    SR = np.empty(nr + 1, np.int64)
    SC = np.empty(nc, np.int64)
    hk = np.empty(nnz + nr + 1, np.float64)
    hv = np.empty(nnz + nr + 1, np.int64)
    failed = np.empty(rows_todo.shape[0], np.int64)
    nfail = 0
    for q in range(rows_todo.shape[0]):
        cur = rows_todo[q]
        if col4row[cur] >= 0:
            continue
        ntouch = 0
        nsr = 0
        nsc = 0
        size = 0
        i = cur
        min_val = 0.0
        sink = -1
        SR[nsr] = cur
        nsr += 1
        while True:
            ui = u[i]
            for e in range(indptr[i], indptr[i + 1]):
                j = indices[e]
                if scanned[j]:
                    continue
                r = min_val + costs[e] - ui - v[j]
                if r < shortest[j]:
                    if shortest[j] == INF:
                        touched[ntouch] = j
                        ntouch += 1
                    shortest[j] = r
                    path[j] = i
                    size = _hpush(hk, hv, size, r, j)
            # pop the closest unscanned column (prefer free columns on exact ties)
            j = -1
            while size > 0:
                key, jj, size = _hpop(hk, hv, size)
                if scanned[jj] or key > shortest[jj]:
                    continue
                j = jj
                break
            if j < 0:
                break
            min_val = shortest[j]
            scanned[j] = True
            SC[nsc] = j
            nsc += 1
            if row4col[j] < 0:
                sink = j
                break
            i = row4col[j]
            SR[nsr] = i
            nsr += 1
        if sink < 0:
            failed[nfail] = cur
            nfail += 1
        else:
            u[cur] += min_val
            for a in range(1, nsr):
                ii = SR[a]
                u[ii] += min_val - shortest[col4row[ii]]
            for a in range(nsc):
                jj = SC[a]
                v[jj] -= min_val - shortest[jj]
            j = sink
            while True:
                ii = path[j]
                row4col[j] = ii
                nxt = col4row[ii]
                col4row[ii] = j
                j = nxt
                if ii == cur:
                    break
        for a in range(ntouch):
            jj = touched[a]
            shortest[jj] = INF
            path[jj] = -1
            scanned[jj] = False
    return failed[:nfail]


def solve_assignment(nr, nc, rows, cols, costs, warm=None):
    """Min-cost assignment of all rows on a sparse edge list. Returns
    (col4row, row4col, u, v, failed_rows)."""
    rows = np.asarray(rows, np.int64)
    cols = np.asarray(cols, np.int64)
    costs = np.asarray(costs, np.float64)
    order = np.lexsort((costs, rows))
    rows, cols, costs = rows[order], cols[order], costs[order]
    indptr = np.zeros(nr + 1, np.int64)
    np.add.at(indptr, rows + 1, 1)
    indptr = np.cumsum(indptr)
    u = np.zeros(nr)
    v = np.zeros(nc)
    col4row = -np.ones(nr, np.int64)
    row4col = -np.ones(nc, np.int64)
    # initialize row duals at their cheapest edge (keeps reduced costs >= 0, v = 0)
    has = np.diff(indptr) > 0
    u[has] = costs[indptr[:-1][has]]
    failed = sap_sparse(nr, nc, indptr, cols, costs, u, v, col4row, row4col,
                        np.arange(nr, dtype=np.int64))
    return col4row, row4col, u, v, failed
