"""Binomial GLM by IRLS, mirroring R's glm.fit() (all binomial links)."""
from __future__ import annotations

import numpy as np
from scipy import special, stats

EPS = np.finfo(float).eps


class Link:
    def __init__(self, name):
        self.name = name

    def linkfun(self, mu):
        n = self.name
        if n == "logit":
            return np.log(mu / (1 - mu))
        if n == "probit":
            return stats.norm.ppf(mu)
        if n == "cloglog":
            return np.log(-np.log1p(-mu))
        if n == "log":
            return np.log(mu)
        if n == "cauchit":
            return stats.cauchy.ppf(mu)
        raise ValueError(n)

    def linkinv(self, eta):
        n = self.name
        if n == "logit":
            return np.clip(special.expit(eta), EPS, 1 - EPS)
        if n == "probit":
            thresh = -stats.norm.ppf(EPS)
            return stats.norm.cdf(np.clip(eta, -thresh, thresh))
        if n == "cloglog":
            return np.clip(-np.expm1(-np.exp(np.minimum(eta, 700))), EPS, 1 - EPS)
        if n == "log":
            return np.maximum(np.exp(eta), EPS)
        if n == "cauchit":
            thresh = -stats.cauchy.ppf(EPS)
            return stats.cauchy.cdf(np.clip(eta, -thresh, thresh))
        raise ValueError(n)

    def mu_eta(self, eta):
        n = self.name
        if n == "logit":
            e = np.exp(-np.abs(eta))
            return np.maximum(e / (1 + e) ** 2, EPS)
        if n == "probit":
            return np.maximum(stats.norm.pdf(eta), EPS)
        if n == "cloglog":
            eta = np.minimum(eta, 700)
            return np.maximum(np.exp(eta) * np.exp(-np.exp(eta)), EPS)
        if n == "log":
            return np.maximum(np.exp(eta), EPS)
        if n == "cauchit":
            return np.maximum(stats.cauchy.pdf(eta), EPS)
        raise ValueError(n)

    def valid_mu(self, mu):
        if self.name == "log":
            return np.all(np.isfinite(mu)) and np.all(mu > 0) and np.all(mu < 1)
        return np.all(np.isfinite(mu)) and np.all(mu > 0) and np.all(mu < 1)


def _binom_dev(y, mu, w):
    with np.errstate(divide="ignore", invalid="ignore"):
        a = np.where(y > 0, y * np.log(y / mu), 0.0)
        b = np.where(y < 1, (1 - y) * np.log((1 - y) / (1 - mu)), 0.0)
    return 2 * np.sum(w * (a + b))


class GLMResult:
    def __init__(self, coef, eta, mu, link, converged, iters, columns, deviance):
        self.coef = coef
        self.linear_predictors = eta
        self.fitted_values = mu
        self.link = link
        self.converged = converged
        self.iter = iters
        self.columns = columns
        self.deviance = deviance

    def __repr__(self):
        return f"<GLM binomial({self.link}) converged={self.converged} iter={self.iter}>"


def _rowwise_dot(X, beta):
    """X @ beta, summing the columns in the same order for every row, so that identical rows
    get bitwise identical results (BLAS may vectorize rows differently, which breaks exact
    ties between units with the same covariates; R's linear predictor keeps them)."""
    out = np.zeros(X.shape[0])
    for j in range(X.shape[1]):
        if beta[j] != 0.0:
            out += X[:, j] * beta[j]
    return out


def _xtwx(X, w, z=None, block=262144):
    """X' diag(w) X and X' (w z), accumulated in row blocks to bound memory."""
    p = X.shape[1]
    A = np.zeros((p, p))
    b = np.zeros(p)
    for s in range(0, X.shape[0], block):
        Xb = X[s:s + block]
        wb = w[s:s + block]
        Xw = Xb * wb[:, None]
        A += Xw.T @ Xb
        if z is not None:
            b += Xw.T @ z[s:s + block]
    return A, b


def glm_binomial(X, y, weights=None, link="logit", maxit=25, epsilon=1e-8, columns=None,
                 overwrite_x=False):
    """Fit a binomial GLM with IRLS. X should include an intercept column if wanted.

    With ``overwrite_x=True`` the columns of X are standardized in place (saves a copy of X
    for large data)."""
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    n, p = X.shape
    w = np.ones(n) if weights is None else np.asarray(weights, dtype=float)
    L = Link(link)

    # Column scaling improves conditioning (fitted values are invariant).
    ctr = X.mean(axis=0)
    sd = np.sqrt(np.maximum(_xtwx(X, np.ones(n))[0].diagonal() / n - ctr ** 2, 0.0))
    sd = X.std(axis=0) if n * p <= 5_000_000 else sd
    is_const = sd < 1e-12
    # With the Cauchit link the working weights can collapse long after the
    # first step. Centering a separating indicator then causes cancellation
    # against the intercept. Keep binary columns sparse and use pivoted QR.
    separated = False
    if link == "cauchit":
        for j in np.flatnonzero(~is_const):
            col = X[:, j]
            if np.all((col == 0) | (col == 1)):
                ctr[j] = 0
                exposed = y[(col == 1) & (w > 0)]
                if exposed.size and (np.all(exposed == 0) or np.all(exposed == 1)):
                    separated = True
    in_place = overwrite_x and X.flags.writeable and n * p > 20_000_000
    Xs = X if in_place else X.copy()
    for j in np.nonzero(~is_const)[0]:
        col = Xs[:, j]
        col -= ctr[j]
        col /= sd[j]

    mustart = (w * y + 0.5) / (w + 1)
    eta = L.linkfun(mustart)
    mu = L.linkinv(eta)
    dev_old = _binom_dev(y, mu, w)
    beta = np.zeros(p)
    converged = False
    ill = None
    it = 0
    for it in range(1, maxit + 1):
        mue = L.mu_eta(eta)
        var = mu * (1 - mu)
        good = (w > 0) & (mue != 0)
        ww2 = np.zeros(n)
        ww2[good] = w[good] * mue[good] ** 2 / var[good]
        z = np.zeros(n)
        z[good] = eta[good] + (y[good] - mu[good]) / mue[good]
        if n * p <= 5_000_000:
            ww = np.sqrt(ww2[good])
            Xw_ = Xs[good] * ww[:, None]
            if ill is None:
                ill = _ill_conditioned(Xw_.T @ Xw_)
            # normal equations square the condition number: use an orthogonal solve when
            # the weighted design is ill conditioned (QR-like accuracy, as R's glm.fit)
            if link == "cauchit":
                from scipy.linalg import lstsq
                beta_new = lstsq(Xw_, z[good] * ww, lapack_driver="gelsy")[0]
            else:
                beta_new = _lstsq(Xw_, z[good] * ww) if ill else _wls(Xw_, z[good] * ww)
            del Xw_
        else:
            A, b = _xtwx(Xs, ww2, z)
            if ill is None:
                ill = _ill_conditioned(A)
            beta_new = _tsqr_solve(Xs, np.sqrt(ww2), z) if ill or link == "cauchit" else _solve_normal(A, b)
        del z
        eta_new = _rowwise_dot(Xs, beta_new)
        mu_new = L.linkinv(eta_new)
        dev = _binom_dev(y, mu_new, w)
        # step halving for non-finite deviance or invalid mu
        halv = 0
        if it == 1 and (not np.isfinite(dev) or not L.valid_mu(mu_new)):
            # as R's glm.fit: no earlier coefficients to step back to
            raise ValueError("no valid set of coefficients has been found: please supply "
                             "starting values")
        while (not np.isfinite(dev) or not L.valid_mu(mu_new)) and halv < 30:
            beta_new = (beta_new + beta) / 2
            eta_new = _rowwise_dot(Xs, beta_new)
            mu_new = L.linkinv(eta_new)
            dev = _binom_dev(y, mu_new, w)
            halv += 1
        beta, eta, mu = beta_new, eta_new, mu_new
        if abs(dev - dev_old) / (abs(dev) + 0.1) < epsilon:
            converged = True
            break
        dev_old = dev
    # back-transform coefficients to original scale
    sc = np.where(is_const, 1.0, sd)
    coef_orig = np.where(is_const, 0.0, beta / sc)
    icpt = is_const & (np.abs(ctr - 1) < 1e-12)
    if icpt.any():
        k = np.argmax(icpt)
        coef_orig[k] = beta[k] - np.sum((beta / sc * ctr)[~is_const])
    if not in_place:
        # final linear predictor as R computes it: raw design times raw coefficients,
        # columns accumulated in order (so identical rows give identical scores)
        eta = _rowwise_dot(X, coef_orig)
        mu = L.linkinv(eta)
    out = GLMResult(coef_orig, eta, mu, link, converged, it, columns, dev)
    out.separating_indicator = bool(separated)
    out.ill_conditioned = bool(ill)
    return out


def glm_binomial_blocked(design, y, weights=None, link="logit", maxit=25, epsilon=1e-8,
                         block=262144):
    """IRLS for a binomial GLM on a design built in row blocks (see SimpleDesign).

    Same algorithm as :func:`glm_binomial`, but the design matrix is never held in memory
    in full, so memory grows with n (a few vectors) rather than n times the number of columns.
    """
    y = np.asarray(y, dtype=float)
    n, p = design.n, design.ncol
    w = np.ones(n) if weights is None else np.asarray(weights, dtype=float)
    L = Link(link)
    buf = np.empty((min(block, n), p), order="F")

    # column means and standard deviations (population), in two passes for accuracy
    ctr = np.zeros(p)
    for s0 in range(0, n, block):
        ctr += design.block(s0, s0 + block, buf).sum(axis=0)
    ctr /= n
    ss = np.zeros(p)
    binary = np.ones(p, dtype=bool)
    counts = np.zeros((2, p), dtype=np.int64)
    for s0 in range(0, n, block):
        Xb = design.block(s0, s0 + block, buf)
        ss += ((Xb - ctr) ** 2).sum(axis=0)
        if link == "cauchit":
            binary &= np.all((Xb == 0) | (Xb == 1), axis=0)
            for arm in (0, 1):
                active = (y[s0:s0 + block] == arm) & (w[s0:s0 + block] > 0)
                counts[arm] += np.sum(Xb[active] == 1, axis=0)
    sd = np.sqrt(ss / n)
    is_const = sd < 1e-12
    separated = False
    if link == "cauchit":
        indicator = binary & ~is_const
        ctr[indicator] = 0
        separated = np.any(indicator & (counts.sum(axis=0) > 0) & (counts.min(axis=0) == 0))
    shift = np.where(is_const, 0.0, ctr)
    scale = np.where(is_const, 1.0, sd)

    def linpred(beta):
        # standardized design times beta, computed from raw blocks
        braw = beta / scale
        c0 = -np.sum(braw * shift)
        eta = np.empty(n)
        for s0 in range(0, n, block):
            eta[s0:s0 + block] = _rowwise_dot(design.block(s0, s0 + block, buf), braw)
        eta += c0
        return eta

    mustart = (w * y + 0.5) / (w + 1)
    eta = L.linkfun(mustart)
    del mustart
    mu = L.linkinv(eta)
    dev_old = _binom_dev(y, mu, w)
    beta = np.zeros(p)
    converged = False
    ill = None
    it = 0
    for it in range(1, maxit + 1):
        mue = L.mu_eta(eta)
        good = (w > 0) & (mue != 0)
        ww2 = np.where(good, w * mue ** 2 / (mu * (1 - mu)), 0.0)
        z = np.where(good, eta + (y - mu) / mue, 0.0)
        del mue
        # raw cross products, then the exact transform to the standardized scale
        Araw = np.zeros((p, p))
        braw = np.zeros(p)
        gw = np.zeros(p)
        for s0 in range(0, n, block):
            Xb = design.block(s0, s0 + block, buf)
            Xw = Xb * ww2[s0:s0 + block, None]
            Araw += Xw.T @ Xb
            braw += Xw.T @ z[s0:s0 + block]
            gw += Xw.sum(axis=0)
        sw_, swz = ww2.sum(), ww2 @ z
        inv = 1.0 / scale
        A = (Araw - np.outer(gw, shift) - np.outer(shift, gw) + sw_ * np.outer(shift, shift)) \
            * np.outer(inv, inv)
        b = (braw - shift * swz) * inv
        if ill is None:
            ill = _ill_conditioned(A)
        if ill or link == "cauchit":
            # blockwise QR (TSQR) of the standardized weighted design: never forms X'WX
            R = None
            sq = np.sqrt(ww2)
            for s0 in range(0, n, block):
                Xb = (design.block(s0, s0 + block, buf) - shift) * inv
                aug = np.c_[Xb * sq[s0:s0 + block, None], z[s0:s0 + block] * sq[s0:s0 + block]]
                R = np.linalg.qr(aug if R is None else np.vstack([R, aug]), mode="r")
            beta_new = _lstsq(R[:p, :p], R[:p, p])
        else:
            beta_new = _solve_normal(A, b)
        del z, ww2, good
        eta_new = linpred(beta_new)
        mu_new = L.linkinv(eta_new)
        dev = _binom_dev(y, mu_new, w)
        halv = 0
        if it == 1 and (not np.isfinite(dev) or not L.valid_mu(mu_new)):
            # as R's glm.fit: no earlier coefficients to step back to
            raise ValueError("no valid set of coefficients has been found: please supply "
                             "starting values")
        while (not np.isfinite(dev) or not L.valid_mu(mu_new)) and halv < 30:
            beta_new = (beta_new + beta) / 2
            eta_new = linpred(beta_new)
            mu_new = L.linkinv(eta_new)
            dev = _binom_dev(y, mu_new, w)
            halv += 1
        beta, eta, mu = beta_new, eta_new, mu_new
        if abs(dev - dev_old) / (abs(dev) + 0.1) < epsilon:
            converged = True
            break
        dev_old = dev
    coef_orig = np.where(is_const, 0.0, beta / scale)
    icpt = is_const & (np.abs(ctr - 1) < 1e-12)
    if icpt.any():
        k = np.argmax(icpt)
        coef_orig[k] = beta[k] - np.sum((beta / scale * ctr)[~is_const])
    for s0 in range(0, n, block):
        eta[s0:s0 + block] = _rowwise_dot(design.block(s0, s0 + block, buf), coef_orig)
    mu = L.linkinv(eta)
    out = GLMResult(coef_orig, eta, mu, link, converged, it, list(design.columns), dev)
    out.separating_indicator = bool(separated)
    out.ill_conditioned = bool(ill)
    return out


COND_MAX = 1e10   # condition number of X'WX above which normal equations are avoided


def _ill_conditioned(A):
    d = np.sqrt(np.clip(np.diag(A), 1e-300, None))
    with np.errstate(all="ignore"):
        c = np.linalg.cond(A / np.outer(d, d))
    return not np.isfinite(c) or c > COND_MAX


def _lstsq(Xw, zw):
    """Least squares by SVD (rank revealing; minimum-norm on aliased columns)."""
    return np.linalg.lstsq(Xw, zw, rcond=None)[0]


def _tsqr_solve(Xs, sq, z, block=262144):
    """Least squares for in-memory designs too large for one dense QR: blockwise QR."""
    p = Xs.shape[1]
    R = None
    for s0 in range(0, Xs.shape[0], block):
        aug = np.c_[Xs[s0:s0 + block] * sq[s0:s0 + block, None], z[s0:s0 + block] * sq[s0:s0 + block]]
        R = np.linalg.qr(aug if R is None else np.vstack([R, aug]), mode="r")
    return _lstsq(R[:p, :p], R[:p, p])


def _solve_normal(A, b):
    """Solve A x = b for a symmetric positive (semi)definite A, with refinement."""
    try:
        c = np.linalg.cholesky(A + 1e-12 * np.eye(len(A)) * np.trace(A) / len(A))
        x = np.linalg.solve(c.T, np.linalg.solve(c, b))
        x = x + np.linalg.solve(c.T, np.linalg.solve(c, b - A @ x))
        return x
    except np.linalg.LinAlgError:
        return np.linalg.lstsq(A, b, rcond=None)[0]


def _wls(Xw, zw):
    XtX = Xw.T @ Xw
    Xtz = Xw.T @ zw
    try:
        c = np.linalg.cholesky(XtX + 1e-12 * np.eye(XtX.shape[0]) * np.trace(XtX) / XtX.shape[0])
        if not np.all(np.isfinite(c)):
            raise np.linalg.LinAlgError
        b = np.linalg.solve(c.T, np.linalg.solve(c, Xtz))
        # refine (iterative refinement) for accuracy
        r = Xtz - XtX @ b
        b = b + np.linalg.solve(c.T, np.linalg.solve(c, r))
        return b
    except np.linalg.LinAlgError:
        return np.linalg.lstsq(Xw, zw, rcond=None)[0]
