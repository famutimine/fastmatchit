"""Probit BART (Chipman, George & McCulloch 2010) for propensity scores.

Compiled MCMC with grow/prune moves, Albert-Chib latent-variable augmentation and the
standard priors (alpha = 0.95, beta = 2, leaf sd = 3 / (k sqrt(m)), k = 2), following the
defaults of dbarts::bart2 (75 trees, 500 burn-in, 1000 kept draws, 4 chains).
"""
from __future__ import annotations

import math
import numpy as np
from numba import njit

MAXN = 256


@njit(cache=True)
def _ndtri(p):
    # Acklam's inverse normal CDF with one Newton refinement
    a = (-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00)
    b = (-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01)
    c = (-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00)
    d = (7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
         3.754408661907416e+00)
    if p <= 0.0:
        return -40.0
    if p >= 1.0:
        return 40.0
    plow = 0.02425
    if p < plow:
        q = math.sqrt(-2 * math.log(p))
        x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / \
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1)
    elif p <= 1 - plow:
        q = p - 0.5
        r = q * q
        x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / \
            (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1)
    else:
        q = math.sqrt(-2 * math.log(1 - p))
        x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / \
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1)
    e = 0.5 * math.erfc(-x / math.sqrt(2)) - p
    u = e * math.sqrt(2 * math.pi) * math.exp(x * x / 2)
    return x - u / (1 + x * u / 2)


@njit(cache=True)
def _pnorm(x):
    return 0.5 * math.erfc(-x / math.sqrt(2.0))


@njit(cache=True)
def _rtnorm(mean, positive):
    # N(mean, 1) truncated to (0, inf) if positive else (-inf, 0)
    if positive:
        lo = _pnorm(-mean)
        u = lo + (1.0 - lo) * np.random.random()
    else:
        hi = _pnorm(-mean)
        u = hi * np.random.random()
    u = min(max(u, 1e-300), 1 - 1e-16)
    return mean + _ndtri(u)


@njit(cache=True)
def _psplit(alpha, beta, depth):
    return alpha * (1.0 + depth) ** (-beta)


@njit(cache=True)
def _loglik(n, s, tau2):
    # log marginal likelihood of a leaf (sigma = 1, mu ~ N(0, tau2)), up to constants
    return -0.5 * math.log(1.0 + n * tau2) + 0.5 * tau2 * s * s / (1.0 + n * tau2)


@njit(cache=True)
def _run_chain(X, y, cuts, ncut, m, n_burn, n_keep, alpha, beta, tau, offset, seed):
    np.random.seed(seed)
    n, p = X.shape
    tau2 = tau * tau
    var = -np.ones((m, MAXN), np.int64)
    cutv = np.zeros((m, MAXN))
    left = -np.ones((m, MAXN), np.int64)
    right = -np.ones((m, MAXN), np.int64)
    parent = -np.ones((m, MAXN), np.int64)
    depth = np.zeros((m, MAXN), np.int64)
    used = np.zeros((m, MAXN), np.bool_)
    leaf = np.zeros((m, MAXN), np.bool_)
    mu = np.zeros((m, MAXN))
    for j in range(m):
        used[j, 0] = True
        leaf[j, 0] = True
    node_of = np.zeros((n, m), np.int64)
    fit_tree = np.zeros((n, m))
    f = np.full(n, offset)
    z = np.zeros(n)
    for i in range(n):
        z[i] = _rtnorm(f[i], y[i] == 1)
    psum = np.zeros(n)
    resid = np.empty(n)
    for it in range(n_burn + n_keep):
        for j in range(m):
            for i in range(n):
                resid[i] = z[i] - f[i] + fit_tree[i, j]
            # leaves and nodes with two leaf children
            nleaf = 0
            nw2 = 0
            leaves = np.empty(MAXN, np.int64)
            w2 = np.empty(MAXN, np.int64)
            for k in range(MAXN):
                if used[j, k] and leaf[j, k]:
                    leaves[nleaf] = k
                    nleaf += 1
                if used[j, k] and not leaf[j, k] and leaf[j, left[j, k]] and leaf[j, right[j, k]]:
                    w2[nw2] = k
                    nw2 += 1
            grow = nleaf == 1 or np.random.random() < 0.5
            if grow:
                eta = leaves[np.random.randint(nleaf)]
                v = np.random.randint(p)
                if ncut[v] == 0:
                    pass
                else:
                    c = cuts[v, np.random.randint(ncut[v])]
                    nl = 0
                    nr = 0
                    sl = 0.0
                    sr = 0.0
                    for i in range(n):
                        if node_of[i, j] == eta:
                            if X[i, v] <= c:
                                nl += 1
                                sl += resid[i]
                            else:
                                nr += 1
                                sr += resid[i]
                    free1 = -1
                    free2 = -1
                    for k in range(1, MAXN):
                        if not used[j, k]:
                            if free1 < 0:
                                free1 = k
                            elif free2 < 0:
                                free2 = k
                                break
                    if nl > 0 and nr > 0 and free2 > 0:
                        d = depth[j, eta]
                        ps = _psplit(alpha, beta, d)
                        ps1 = _psplit(alpha, beta, d + 1)
                        lr = _loglik(nl, sl, tau2) + _loglik(nr, sr, tau2) - _loglik(nl + nr, sl + sr, tau2)
                        # nodes with two leaf children after the grow
                        w2new = nw2 + 1
                        par = parent[j, eta]
                        if par >= 0:
                            sib = left[j, par] if right[j, par] == eta else right[j, par]
                            if leaf[j, sib]:
                                w2new -= 1
                        pg = 1.0 if nleaf == 1 else 0.5
                        log_r = math.log(0.5 / pg) + math.log(nleaf / w2new) + \
                            math.log(ps) + 2 * math.log(1 - ps1) - math.log(1 - ps) + lr
                        if math.log(np.random.random()) < log_r:
                            l_, r_ = free1, free2
                            used[j, l_] = True
                            used[j, r_] = True
                            leaf[j, l_] = True
                            leaf[j, r_] = True
                            leaf[j, eta] = False
                            var[j, eta] = v
                            cutv[j, eta] = c
                            left[j, eta] = l_
                            right[j, eta] = r_
                            parent[j, l_] = eta
                            parent[j, r_] = eta
                            depth[j, l_] = d + 1
                            depth[j, r_] = d + 1
                            for i in range(n):
                                if node_of[i, j] == eta:
                                    node_of[i, j] = l_ if X[i, v] <= c else r_
            else:
                eta = w2[np.random.randint(nw2)]
                l_ = left[j, eta]
                r_ = right[j, eta]
                nl = 0
                nr = 0
                sl = 0.0
                sr = 0.0
                for i in range(n):
                    if node_of[i, j] == l_:
                        nl += 1
                        sl += resid[i]
                    elif node_of[i, j] == r_:
                        nr += 1
                        sr += resid[i]
                d = depth[j, eta]
                ps = _psplit(alpha, beta, d)
                ps1 = _psplit(alpha, beta, d + 1)
                lr = _loglik(nl + nr, sl + sr, tau2) - _loglik(nl, sl, tau2) - _loglik(nr, sr, tau2)
                nleaf_new = nleaf - 1
                pg_new = 1.0 if nleaf_new == 1 else 0.5
                log_r = math.log(pg_new / 0.5) + math.log(nw2 / nleaf_new) + \
                    math.log(1 - ps) - math.log(ps) - 2 * math.log(1 - ps1) + lr
                if math.log(np.random.random()) < log_r:
                    used[j, l_] = False
                    used[j, r_] = False
                    leaf[j, eta] = True
                    var[j, eta] = -1
                    left[j, eta] = -1
                    right[j, eta] = -1
                    for i in range(n):
                        if node_of[i, j] == l_ or node_of[i, j] == r_:
                            node_of[i, j] = eta
            # draw leaf values
            cnt = np.zeros(MAXN)
            ssum = np.zeros(MAXN)
            for i in range(n):
                k = node_of[i, j]
                cnt[k] += 1
                ssum[k] += resid[i]
            for k in range(MAXN):
                if used[j, k] and leaf[j, k]:
                    prec = 1.0 / tau2 + cnt[k]
                    mu[j, k] = ssum[k] / prec + np.random.normal() / math.sqrt(prec)
            for i in range(n):
                newv = mu[j, node_of[i, j]]
                f[i] += newv - fit_tree[i, j]
                fit_tree[i, j] = newv
        for i in range(n):
            z[i] = _rtnorm(f[i], y[i] == 1)
        if it >= n_burn:
            for i in range(n):
                psum[i] += _pnorm(f[i])
    return psum / n_keep


class BARTResult:
    def __init__(self, p_mean, n_trees, n_chains):
        self.p_mean = p_mean
        self.eta_mean = None
        self.n_trees, self.n_chains = n_trees, n_chains

    def __repr__(self):
        return f"<BART probit: {self.n_trees} trees x {self.n_chains} chains>"


def bart_probit(X, y, n_trees=75, n_burn=500, n_samples=1000, n_chains=4, k=2.0,
                alpha=0.95, beta=2.0, numcut=100, seed=0):
    X = np.ascontiguousarray(X, float)
    y = np.asarray(y, np.int64)
    n, p = X.shape
    cuts = np.zeros((p, numcut))
    ncut = np.zeros(p, np.int64)
    for v in range(p):
        u = np.unique(X[:, v])
        if len(u) <= 1:
            continue
        mids = (u[:-1] + u[1:]) / 2
        if len(mids) > numcut:
            mids = np.linspace(u[0], u[-1], numcut + 2)[1:-1]
        cuts[v, :len(mids)] = mids
        ncut[v] = len(mids)
    from scipy.stats import norm
    offset = float(norm.ppf(np.clip(y.mean(), 1e-6, 1 - 1e-6)))
    tau = 3.0 / (k * np.sqrt(n_trees))
    ps = np.zeros(n)
    for ch in range(n_chains):
        ps += _run_chain(X, y, cuts, ncut, n_trees, n_burn, n_samples, alpha, beta, tau,
                         offset, seed * 1000 + ch + 1)
    return BARTResult(ps / n_chains, n_trees, n_chains)
