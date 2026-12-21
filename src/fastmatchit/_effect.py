"""Treatment effect estimation after matching.

R MatchIt leaves effect estimation to other packages; its "Estimating Effects" vignette
recommends a weighted outcome regression with the treatment interacted with the covariates,
followed by g-computation (marginaleffects::avg_comparisons) and cluster-robust or
heteroskedasticity-robust standard errors (sandwich). `estimate_effect()` implements that
recommended workflow with numpy and scipy only, so no extra library is needed.

The estimate is a linear function of the regression coefficients, so the delta-method
standard error is exact: se = sqrt(c' V c).
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy import stats

from . import _design as D

_VCOV_TYPES = ("cluster", "CR2", "HC0", "HC1", "HC2", "HC3", "const")


# --------------------------------------------------------------------------- result object

@dataclass
class EffectResult:
    """Result of :func:`estimate_effect`."""
    estimate: float
    std_error: float
    statistic: float
    p_value: float
    conf_low: float
    conf_high: float
    conf_level: float
    estimand: str
    outcome: str
    treatment: str
    vcov: str
    cluster: list | None
    n: int
    n_treated: int
    n_control: int
    covariates: list = field(default_factory=list)
    interaction: bool = True
    coefficients: pd.DataFrame | None = None
    contrast: pd.Series | None = None
    n_clusters: dict | None = None
    df_resid: int | None = None
    df: float | None = None
    notes: list = field(default_factory=list)
    diagnostics: dict = field(default_factory=dict)

    @property
    def distribution(self) -> str:
        """Reference distribution of the statistic: "t" (CR2) or "normal"."""
        return "t" if self.vcov == "CR2" else "normal"

    def to_frame(self) -> pd.DataFrame:
        """One-row DataFrame with the estimate and its uncertainty. The statistic is the
        estimate divided by its standard error; `distribution` names its reference law and
        `df` gives the degrees of freedom of a t reference (missing for a normal one)."""
        lo, hi = _ci_labels(self.conf_level)
        return pd.DataFrame({"estimand": [self.estimand], "estimate": [self.estimate],
                             "std_error": [self.std_error], "statistic": [self.statistic],
                             "distribution": [self.distribution],
                             "df": [self.df if self.df is not None else np.nan],
                             "p_value": [self.p_value], lo: [self.conf_low], hi: [self.conf_high],
                             "n": [self.n]})

    def __repr__(self) -> str:
        lo, hi = _ci_labels(self.conf_level)
        if self.vcov == "cluster":
            se_txt = f"cluster-robust (HC1), clustered on {', '.join(self.cluster)}"
        elif self.vcov == "CR2":
            se_txt = (f"cluster-robust (CR2), clustered on {', '.join(self.cluster)}; "
                      f"t interval with {self.df:.1f} Satterthwaite df")
        elif self.vcov == "const":
            se_txt = "conventional (not robust)"
        else:
            se_txt = f"robust ({self.vcov})"
        adj = "none" if not self.covariates else (
            ("treatment x covariate interactions with " if self.interaction else "") +
            (", ".join(self.covariates) if len(self.covariates) <= 8
             else f"{len(self.covariates)} covariates"))
        p = ("NA" if not np.isfinite(self.p_value) else
             "<0.001" if self.p_value < 0.001 else f"{self.p_value:.3f}")
        zt = "t" if self.vcov == "CR2" else "z"
        head = (f"{'Estimand':<9}{'Estimate':>12}{'Std. Error':>12}{zt:>8}"
                f"{'Pr(>|' + zt + '|)':>10}{lo:>12}{hi:>12}")
        row = (f"{self.estimand:<9}{self.estimate:>12.4g}{self.std_error:>12.4g}"
               f"{self.statistic:>8.2f}{p:>10}{self.conf_low:>12.4g}{self.conf_high:>12.4g}")
        return "\n".join([
            "Treatment effect (g-computation on a weighted outcome regression)",
            f" Outcome: {self.outcome}   Treatment: {self.treatment}",
            "", head, row, "",
            f" Covariate adjustment: {adj}",
            f" Standard errors: {se_txt}",
            f" Sample: {self.n} rows ({self.n_treated} treated, {self.n_control} control)",
        ] + ([f" Clusters: " + ", ".join(f"{k} {v}" for k, v in self.n_clusters.items())]
             if self.n_clusters else []) + [f" Note: {t}" for t in self.notes])


def _ci_labels(level):
    a = (1 - level) / 2 * 100
    return f"{a:g} %", f"{100 - a:g} %"


# --------------------------------------------------------------------------- linear algebra

def _keep_columns(Xw, tol=1e-7):
    """Columns kept by R's lm (dqrdc2): a column is aliased when its residual, after
    projecting on the earlier kept columns, is below tol times its original norm."""
    keep = []
    Q = np.zeros((Xw.shape[0], 0))
    for j in range(Xw.shape[1]):
        v = Xw[:, j]
        nv = np.linalg.norm(v)
        if nv == 0:
            continue
        r = v - Q @ (Q.T @ v)
        r = r - Q @ (Q.T @ r)
        nr = np.linalg.norm(r)
        if nr > tol * nv:
            keep.append(j)
            Q = np.column_stack([Q, r / nr])
    return np.array(keep, dtype=int)


_LARGE = 20_000_000      # design entries above which block-wise algebra is used
_BLOCK = 262144


def _cross(X, w):
    """X' diag(w) X in row blocks."""
    k = X.shape[1]
    A = np.zeros((k, k))
    for s0 in range(0, X.shape[0], _BLOCK):
        Xb = X[s0:s0 + _BLOCK]
        A += (Xb * w[s0:s0 + _BLOCK, None]).T @ Xb
    return A


def _cross_vec(X, w, y):
    return X.T @ (w * y)


def _keep_columns_gram(A, tol=1e-7):
    """Aliased-column rule of _keep_columns, applied to the Gram matrix A = X'WX: column j is
    kept when the norm of its residual on the earlier kept columns exceeds tol times its norm."""
    keep = []
    for j in range(A.shape[0]):
        ajj = A[j, j]
        if ajj <= 0:
            continue
        if keep:
            K = np.array(keep)
            r2 = ajj - A[j, K] @ np.linalg.solve(A[np.ix_(K, K)], A[K, j])
        else:
            r2 = ajj
        if r2 > (tol ** 2) * ajj:
            keep.append(j)
    return np.array(keep, dtype=int)


def _contrast_estimable(c, keep, k, Xw=None, A=None, ref=None, rtol=1e-6):
    """Is the contrast c identified by the weighted design? The test is made in equilibrated
    coordinates, so that it does not depend on the units of any column: every nonzero column
    of the weighted design is divided by its norm s_j and the contrast becomes c_j / s_j.
    The null space of the equilibrated design (dimension k - len(keep), the number of aliased
    columns) is taken from a singular value decomposition (an eigendecomposition of the
    equilibrated Gram matrix on the large-data path), and c is estimable when its projection
    on that null space is below rtol times its norm. A column that is zero in the matched
    sample has a free coefficient: c is then estimable only if c_j is zero, judged against
    ref[j], the largest magnitude of the variable behind that column (so again free of units).
    Returns (estimable, list of (column index, share of the contrast in the null space))."""
    keep = np.asarray(keep, int)
    if A is not None:
        norms = np.sqrt(np.clip(np.diag(A), 0, None))
    else:
        norms = np.linalg.norm(Xw, axis=0)
    zero = norms == 0
    nz = np.nonzero(~zero)[0]
    bad = []
    for j in np.nonzero(zero)[0]:
        r = 1.0 if ref is None or not np.isfinite(ref[j]) or ref[j] <= 0 else float(ref[j])
        if abs(c[j]) > rtol * r:
            bad.append((int(j), 1.0))
    nkeep_nz = len(set(keep.tolist()) & set(nz.tolist()))
    null_dim = len(nz) - nkeep_nz
    if null_dim > 0:
        s = norms[nz]
        ct = c[nz] / s
        cn = np.linalg.norm(ct)
        if A is not None:
            At = A[np.ix_(nz, nz)] / np.outer(s, s)
            lam, U = np.linalg.eigh((At + At.T) / 2)
            N = U[:, :null_dim]                      # eigenvalues in ascending order
        else:
            _, _, Vt = np.linalg.svd(Xw[:, nz] / s, full_matrices=Xw.shape[0] < len(nz))
            N = Vt[-null_dim:].T                     # singular values in descending order
        proj = N.T @ ct
        share = float(np.linalg.norm(proj) / cn) if cn > 0 else 0.0
        if share > rtol:
            # name the aliased columns that carry the offending null directions
            load = np.abs(N @ proj)
            dropped = [j for j in nz if j not in set(keep.tolist())]
            for j in dropped:
                if load[np.searchsorted(nz, j)] > rtol * cn:
                    bad.append((int(j), share))
            if not any(j in dropped for j, _ in bad):
                bad.append((int(dropped[0]) if dropped else int(nz[0]), share))
    return not bad, bad


def _cr2(X, w, resid, codes, G, c, return_p=False, coefficient_map=None):
    """Bias-reduced cluster-robust variance (CR2; Bell and McCaffrey 2002) for a weighted
    least squares fit with analysis weights w, with an identity working variance (the
    weights are not treated as inverse variances), and the Satterthwaite degrees of freedom
    of the contrast c under that working model (Pustejovsky and Tipton 2018). This is the
    default of clubSandwich::vcovCR() for a weighted lm.

    With M = (X'WX)^-1, H = X M X'W and B_g = (I - H)_g. (I - H)_g.' (the rows of cluster g),
    the adjustment is A_g = B_g^(-1/2) (pseudo-inverse square root when singular) and
    V = M sum_g X_g'W_g A_g e_g e_g' A_g W_g X_g M. Returns (V, df[, p]) where p stacks
    p_g = A_g W_g X_g M c, so that c'Vc = sum_g (p_g' e_g)^2."""
    from scipy.linalg import cho_factor, cho_solve, solve_triangular
    n, k = X.shape
    A = _cross(X, w)
    # work with Z = X R^-1 (R'R = X'WX, Cholesky), which avoids forming the inverse:
    # X_g M X_g' = Z_g Z_g' and X_g M Q M X_g' = Z_g (Z'W^2 Z) Z_g'
    R = np.linalg.cholesky(A).T
    Rinv = solve_triangular(R, np.eye(k), lower=False)
    M = Rinv @ Rinv.T
    ZW2Z = _cross(X @ Rinv, w * w) if n * k <= _LARGE else Rinv.T @ _cross(X, w * w) @ Rinv
    MQM = Rinv @ ZW2Z @ Rinv.T
    Mc = cho_solve(cho_factor(A), c)
    order = np.argsort(codes, kind="stable")
    sizes = np.bincount(codes, minlength=G)
    starts = np.r_[0, np.cumsum(sizes)[:-1]]
    meat = np.zeros((k, k))
    alpha = np.zeros((k, G))
    beta = np.zeros((k, G))
    d = np.zeros(G)
    lost = hh = max_lev = 0.0
    if coefficient_map is not None:
        # Each reported coefficient is a contrast in the fitted basis.
        transforms = M @ coefficient_map.T
        total_coef = np.einsum("ij,ij->i", coefficient_map @ MQM, coefficient_map)
        lost_coef = np.zeros(len(coefficient_map))
    pvec = np.zeros(n) if return_p else None
    for ng in np.unique(sizes):
        if ng == 0:
            continue
        gs = np.nonzero(sizes == ng)[0]
        idx = order[starts[gs][:, None] + np.arange(ng)[None, :]]     # (m, ng)
        Xg = X[idx]                                                   # (m, ng, k)
        wg = w[idx]
        eg = resid[idx]
        Zg = Xg @ Rinv
        T = np.einsum("mik,mjk->mij", Zg, Zg)
        Bg = (np.eye(ng)[None] - T * wg[:, None, :] - wg[:, :, None] * T
              + np.einsum("mik,kl,mjl->mij", Zg, ZW2Z, Zg))
        Bg = (Bg + np.transpose(Bg, (0, 2, 1))) / 2
        lam, U = np.linalg.eigh(Bg)
        tiny = 1e-12 * max(1.0, float(np.abs(lam).max()))
        inv_sqrt = np.where(lam > tiny, 1.0 / np.sqrt(np.clip(lam, tiny, None)), 0.0)
        Ag = np.einsum("mij,mj,mkj->mik", U, inv_sqrt, U)
        ue = np.einsum("mij,mj->mi", Ag, eg)
        sg = np.einsum("mik,mi->mk", Xg, wg * ue)                    # X_g' W_g A_g e_g
        meat += sg.T @ sg
        hg = wg * np.einsum("mik,k->mi", Xg, Mc)                     # W_g X_g M c
        # with a singular B_g, A_g B_g A_g is the projector P_g on the range of B_g and the
        # expected CR2 variance misses |(I - P_g) h_g|^2; measure that part
        coef = np.einsum("mji,mj->mi", U, hg)
        keep_ev = lam > tiny
        lost += float(np.sum(coef[~keep_ev] ** 2))
        if coefficient_map is not None and not keep_ev.all():
            # Sum projections on unsupported eigenvectors, in bounded batches.
            blocks, cols = np.nonzero(~keep_ev)
            step = max(1, min(4096, 1000000 // (ng * k)))
            for start in range(0, len(blocks), step):
                b = blocks[start:start + step]
                j = cols[start:start + step]
                null_scores = np.einsum("ij,ijk->ik", U[b, :, j] * wg[b], Xg[b])
                lost_coef += np.sum((null_scores @ transforms) ** 2, axis=0)
        hh += float((hg ** 2).sum())
        max_lev = max(max_lev, float((wg * np.einsum("mik,mik->mi", Zg, Zg)).max()))
        pg = np.einsum("mij,mj->mi", Ag, hg)
        d[gs] = np.einsum("mi,mi->m", pg, pg)
        alpha[:, gs] = np.einsum("mik,mi->mk", Xg, pg).T
        beta[:, gs] = np.einsum("mik,mi->mk", Xg, wg * pg).T
        if return_p:
            pvec[idx.ravel()] = pg.ravel()
    V = M @ meat @ M
    diag = {"cr2_lost_variance_share": max(0.0, float(lost / hh)) if hh > 0 else 0.0,
            "max_leverage": float(max_lev), "smallest_cluster": int(sizes[sizes > 0].min()),
            "_rank": int(min(G, n - k))}
    if coefficient_map is not None:
        diag["_coef_share"] = np.divide(lost_coef, total_coef, out=np.full_like(lost_coef, np.inf),
                                        where=np.isfinite(total_coef) & (total_coef > 0))
    # Gram matrix of the contrast's quadratic form: D + L'KL with L = [alpha; beta]
    L = np.vstack([alpha, beta])
    K = np.block([[MQM, -M], [-M, np.zeros((k, k))]])
    lkl = np.einsum("ig,ij,jg->g", L, K, L)
    tr = d.sum() + lkl.sum()
    KLL = K @ (L @ L.T)
    fro2 = (d ** 2).sum() + 2 * (d * lkl).sum() + np.trace(KLL @ KLL)
    df = float(tr ** 2 / fro2) if fro2 > 0 else np.nan
    return (V, df, diag, pvec) if return_p else (V, df, diag)


def _cluster_sums(X, u, codes, G):
    """For each cluster g, sum over its rows of u_i x_i (a G x k matrix)."""
    k = X.shape[1]
    S = np.zeros((G, k))
    for j in range(k):
        S[:, j] = np.bincount(codes, weights=X[:, j] * u, minlength=G)
    return S


MIN_CLUSTERS_WARN = 20
CR2_UNSUPPORTED_TOL = 1e-8  # numerical tolerance on the working-model share of the contrast
                            # carried by residual directions that the design cannot observe
LOW_DF = 4.0                # Satterthwaite df below which a CR2 interval gets a warning


def _vcov(X, w, resid, kind, clusters, notes=None):
    n, k = X.shape
    if n <= k:
        raise ValueError(f"no residual degrees of freedom: {n} rows for {k} coefficients; "
                         "use fewer covariates or interaction=False")
    B = np.linalg.inv(_cross(X, w))
    u = w * resid                       # score of row i is u_i x_i
    if kind == "const":
        sigma2 = np.sum(w * resid ** 2) / (n - k)
        return B * sigma2
    if kind == "cluster":
        # sandwich::vcovCL default: type "HC1" with G/(G-1) cluster adjustment; several
        # cluster variables are combined by inclusion-exclusion (Cameron, Gelbach, Miller).
        cols = list(clusters.columns)
        V = np.zeros((k, k))
        from itertools import combinations
        for r in range(1, len(cols) + 1):
            for combo in combinations(cols, r):
                if len(combo) > 1:
                    g = pd.MultiIndex.from_frame(clusters[list(combo)])
                    codes, uniq = pd.factorize(g, sort=False)
                else:
                    codes, uniq = pd.factorize(clusters[combo[0]], sort=False)
                G = len(uniq)
                if G < 2:
                    raise ValueError(f"cluster variable {' x '.join(combo)} has {G} cluster; "
                                     "cluster-robust standard errors need at least two clusters "
                                     "(with one cluster the score sum is zero by construction)")
                S = _cluster_sums(X, u, np.asarray(codes), G)
                adj = G / (G - 1)
                V += (-1) ** (r + 1) * adj * (S.T @ S)
        return B @ V @ B * (n - 1) / (n - k)
    # heteroskedasticity-consistent types, as in sandwich::vcovHC for a weighted lm
    meat = np.zeros((k, k))
    for s0 in range(0, n, _BLOCK):
        Xb = X[s0:s0 + _BLOCK]
        e2 = u[s0:s0 + _BLOCK] ** 2
        if kind in ("HC2", "HC3"):
            h = np.einsum("ij,jk,ik->i", Xb, B, Xb) * w[s0:s0 + _BLOCK]
            if notes is not None and (h > 1 - 1e-8).any() and "leverage" not in " ".join(notes):
                notes.append(f"{kind}: some observations have leverage 1; their residuals carry "
                             "no information and the standard error may be understated")
            h = np.clip(h, 0, 1 - 1e-12)
            e2 = e2 / (1 - h) if kind == "HC2" else e2 / (1 - h) ** 2
        meat += (Xb * e2[:, None]).T @ Xb
    V = B @ meat @ B
    if kind == "HC1":
        V = V * n / (n - k)
    return V


# --------------------------------------------------------------------------- main function

def _rhs_from_formula(formula):
    if not isinstance(formula, str):
        raise ValueError("pass `covariates` explicitly when the matching formula is not a string")
    _, rhs = D.split_formula(formula)
    return rhs


def estimate_effect(m, outcome, covariates=None, estimand=None, data=None, vcov="auto",
                    cluster=None, interaction=True, conf_level=0.95):
    """Estimate the treatment effect in a matched sample.

    Follows the approach recommended in R MatchIt's "Estimating Effects" vignette: fit a
    weighted linear regression of the outcome on the treatment, the covariates and their
    interaction, then average the predicted difference between treatment and control
    (g-computation) over the target population of the estimand, with robust standard errors.

    Parameters
    ----------
    m : MatchIt
        Result of :func:`matchit`.
    outcome : str
        Name of the outcome column (it must be in the data passed to ``matchit`` or ``data``).
    covariates : None, str, list or False
        Covariates for regression adjustment. ``None`` (default) uses the right-hand side of
        the matching formula. A string is a formula right-hand side (``"age + educ + race"``);
        a list gives column names. ``False`` or ``[]`` fits no covariates (a weighted
        difference in means).
    estimand : {"ATT", "ATC", "ATE"}, optional
        Defaults to the estimand used for matching. Selects the units whose predictions are
        averaged: treated (ATT), control (ATC) or all matched units (ATE).
    data : DataFrame, optional
        Matched data to analyze instead of ``m.match_data()``; for example the output of
        ``m.get_matches()`` after matching with replacement.
    vcov : {"auto", "cluster", "CR2", "HC0", "HC1", "HC2", "HC3", "const"}
        Standard error type. ``"auto"`` clusters on the subclass (matched pair or set) when
        one is available and matching was without replacement, using CR2 with a t interval;
        it clusters on subclass and id (HC1, two-way) for ``get_matches()`` output and uses
        HC3 otherwise. CR2 is the default for subclass clustering because, in the coverage
        study in ``benchmark/inference``, the HC1 estimator understated the variability of
        estimates after full matching (nominal 95% intervals covered 76% to 91% of the time),
        while CR2 intervals covered 95% to 99%.
        ``"cluster"`` is the HC1-type estimator of ``sandwich::vcovCL`` with a normal
        interval. ``"CR2"`` is the bias-reduced cluster-robust estimator of Bell and McCaffrey
        (2002) with a t interval on Satterthwaite degrees of freedom (Pustejovsky and Tipton
        2018), as in ``clubSandwich``; it is often better calibrated when a few subclasses
        carry much of the weight. The variance of observations that the regression fits exactly
        within a subclass (for example the only treated or control unit in a covariate cell)
        is not identified; when any part of the effect's variance comes from them (more than
        a numerical tolerance of 1e-8 of it under the identity working model), the estimate
        is returned without standard error or interval, with an explanation, and
        ``result.diagnostics`` gives the working-model share. Degrees of freedom below 4 give
        a warning; df outside [1, min(G, n - k)] (an upper bound on the rank) withhold
        inference. With CR2, coefficient standard errors are withheld for coefficients whose
        own variance has such an unidentified part, and all of them when inference on the
        effect is withheld. Covariates are centered at their weighted mean in the target
        group (measured from an observed target unit) and scaled before the fit, so in exact
        arithmetic the results do not depend on the origin, scale or coding direction of any
        covariate.
    cluster : str or list of str, optional
        Cluster variable(s) when ``vcov="cluster"``. Defaults to ``"subclass"``.
    interaction : bool
        Interact the treatment with the covariates (default, recommended).
    conf_level : float
        Confidence level for the interval.

    Returns
    -------
    EffectResult
    """
    if not 0 < conf_level < 1:
        raise ValueError("`conf_level` must be between 0 and 1")
    tname = m.treat_name
    estimand = (estimand or m.estimand).upper()
    if estimand not in ("ATT", "ATC", "ATE"):
        raise ValueError("`estimand` must be 'ATT', 'ATC' or 'ATE'")
    from_matches = data is not None and "id" in data.columns and "subclass" in data.columns \
        and len(data) != data["id"].nunique()
    md = m.match_data() if data is None else data
    for col in (outcome, tname, "weights"):
        if col not in md.columns:
            raise ValueError(f"column '{col}' not found in the matched data")

    # covariate specification
    if covariates is None:
        rhs = _rhs_from_formula(m.formula)
    elif covariates is False or (isinstance(covariates, (list, tuple)) and len(covariates) == 0):
        rhs = ""
    elif isinstance(covariates, str):
        rhs = covariates.split("~", 1)[-1].strip()
    else:
        rhs = " + ".join(str(c) for c in covariates)
    rhs = rhs.strip()
    if rhs in ("1", "0"):
        rhs = ""

    y = pd.to_numeric(md[outcome], errors="coerce").to_numpy(float)
    a = pd.to_numeric(md[tname], errors="coerce").to_numpy(float)
    w = md["weights"].to_numpy(float)
    if rhs:
        Xc = D.model_matrix(rhs, md, full_rank=True, intercept=False)
        cov_names = list(Xc.columns)
        Xc = Xc.to_numpy(float)
    else:
        Xc = np.zeros((len(md), 0))
        cov_names = []
    ok = np.isfinite(y) & np.isfinite(a) & np.isfinite(w) & (w > 0) & np.all(np.isfinite(Xc), axis=1)
    if not np.all(np.isin(a[ok], (0, 1))):
        raise ValueError("the treatment must be binary (0/1)")
    y, a, w, Xc = y[ok], a[ok], w[ok], Xc[ok]
    sub = md.loc[ok]
    n = len(y)
    if n == 0 or a.min() == a.max():
        raise ValueError("the matched data must contain both treated and control units")

    names = ["(Intercept)", tname] + cov_names + \
        ([f"{tname}:{c}" for c in cov_names] if interaction and cov_names else [])
    # target group of the estimand and its weights
    target = {"ATT": a == 1, "ATC": a == 0, "ATE": np.ones(n, bool)}[estimand]
    wt = w[target] / w[target].sum()
    # center every covariate at its weighted mean in the target group and scale it to unit
    # maximum magnitude. The fitted values do not change (the column space is the same), but
    # the effect becomes the coefficient of the treatment, c = e_treat, with no covariate
    # means in the contrast. This makes the estimability test, the fit and the variance free
    # of the origin and units of every covariate (an offset of 10^6 in a covariate no longer
    # enters the arithmetic).
    k0 = Xc.shape[1]
    if k0:
        # Subtract an observed target first so a constant target column is
        # exactly zero even when floating-point weights do not sum to one.
        anchor = Xc[np.argmax(target)].copy()
        Xc = Xc - anchor
        delta = wt @ Xc[target]
        Xc -= delta
        mu = anchor + delta
        sx = np.abs(Xc).max(axis=0)
        sx[~(sx > 0)] = 1.0
        Xc /= sx
    else:
        mu = sx = np.zeros(0)
    X = np.empty((n, len(names)), order="F")
    X[:, 0] = 1.0
    X[:, 1] = a
    if k0:
        X[:, 2:2 + k0] = Xc
        if interaction:
            np.multiply(Xc, a[:, None], out=X[:, 2 + k0:])
    del Xc
    k_full = X.shape[1]
    c_full = np.zeros(k_full)
    c_full[1] = 1.0
    large = X.size > _LARGE
    if large:
        A = _cross(X, w)
        keep = _keep_columns_gram(A)
    else:
        keep = _keep_columns(X * np.sqrt(w)[:, None])
    if 1 not in keep:
        raise ValueError("the treatment coefficient cannot be estimated (treatment is collinear "
                         "with the covariates)")
    if len(keep) < k_full:
        ok_c, bad = _contrast_estimable(c_full, keep, k_full,
                                        A=A if large else None,
                                        Xw=None if large else X * np.sqrt(w)[:, None])
        if not ok_c:
            cols = ", ".join(f"'{names[j]}'" for j, _ in bad)
            raise ValueError(
                f"the {estimand} is not estimable from this design: the column(s) {cols} are "
                "collinear with other columns in the matched sample, and coefficient vectors "
                "that fit the data equally well give different effects. Drop or recode the "
                "covariate(s) involved, or use interaction=False if a common covariate slope "
                "is acceptable")
        X = np.asfortranarray(X[:, keep])
    # map from the centered, scaled coefficients to those of the original covariates, used
    # only to report the coefficient table and the contrast in the original parametrization
    Lmap = np.eye(k_full)
    for j in range(k0):
        Lmap[0, 2 + j] = -mu[j] / sx[j]
        Lmap[2 + j, 2 + j] = 1.0 / sx[j]
        if interaction:
            Lmap[1, 2 + k0 + j] = -mu[j] / sx[j]
            Lmap[2 + k0 + j, 2 + k0 + j] = 1.0 / sx[j]
    Lmap = Lmap[np.ix_(keep, keep)]
    names = [names[j] for j in keep]
    cvec = c_full[keep]
    # solve in equilibrated coordinates (unit-norm weighted columns)
    if large:
        A = A[np.ix_(keep, keep)]
        sc = np.sqrt(np.diag(A))
        beta = np.linalg.solve(A / np.outer(sc, sc), _cross_vec(X, w, y) / sc) / sc
    else:
        sw = np.sqrt(w)
        Xw = X * sw[:, None]
        sc = np.linalg.norm(Xw, axis=0)
        beta, *_ = np.linalg.lstsq(Xw / sc, y * sw, rcond=None)
        beta = beta / sc
        del Xw
    resid = y - X @ beta

    # standard error type
    if vcov == "auto":
        replace = bool(m.info.get("replace")) if hasattr(m, "info") else False
        if from_matches:
            vcov, cluster = "cluster", ["subclass", "id"]
        elif "subclass" in sub.columns and not replace and m.method != "subclass" \
                and sub["subclass"].notna().all():
            vcov, cluster = "CR2", ["subclass"]
        else:
            vcov = "HC3"
    if vcov not in _VCOV_TYPES:
        raise ValueError(f"`vcov` must be one of {('auto',) + _VCOV_TYPES}")
    clusters = None
    if vcov == "cluster":
        cluster = ["subclass"] if cluster is None else ([cluster] if isinstance(cluster, str)
                                                        else list(cluster))
        for c in cluster:
            if c not in sub.columns:
                raise ValueError(f"cluster variable '{c}' not found in the matched data")
            if sub[c].isna().any():
                raise ValueError(f"cluster variable '{c}' has missing values")
        clusters = sub[cluster].reset_index(drop=True)
    elif vcov == "CR2":
        cluster = ["subclass"] if cluster is None else ([cluster] if isinstance(cluster, str)
                                                        else list(cluster))
        if len(cluster) != 1:
            raise ValueError("vcov='CR2' supports one cluster variable")
        for c in cluster:
            if c not in sub.columns:
                raise ValueError(f"cluster variable '{c}' not found in the matched data")
            if sub[c].isna().any():
                raise ValueError(f"cluster variable '{c}' has missing values")
        clusters = sub[cluster].reset_index(drop=True)
    else:
        cluster = None
    notes = []
    inference_ok = True
    diagnostics = {}
    n_clusters = None
    if clusters is not None:
        n_clusters = {c: int(clusters[c].nunique()) for c in clusters.columns}
        few = [c for c, g in n_clusters.items() if g < MIN_CLUSTERS_WARN]
        if few and min(n_clusters.values()) >= 2:
            notes.append(f"few clusters ({', '.join(f'{c}: {n_clusters[c]}' for c in few)}); "
                         "cluster-robust standard errors and their intervals may be unreliable")
    df_t = None
    if vcov == "CR2":
        codes, uniq = pd.factorize(clusters[cluster[0]], sort=False)
        if len(uniq) < 2:
            raise ValueError("CR2 standard errors need at least two clusters")
        if n <= X.shape[1]:
            raise ValueError(f"no residual degrees of freedom: {n} rows for {X.shape[1]} "
                             "coefficients; use fewer covariates or interaction=False")
        V, df_t, diagnostics = _cr2(X, w, resid, np.asarray(codes), len(uniq), cvec,
                                       coefficient_map=Lmap)
        diagnostics["df"] = df_t
        diagnostics["working_model"] = "identity working covariance (CR2 default)"
        share = diagnostics["cr2_lost_variance_share"]
        rank_q = diagnostics.pop("_rank")
        diagnostics["df_upper_bound"] = rank_q
        shares = diagnostics.pop("_coef_share")
        diagnostics["coefficient_lost_variance_shares"] = dict(zip(names, shares.tolist()))
        unsupported = (~np.isfinite(shares)) | (shares > CR2_UNSUPPORTED_TOL)
        if share > CR2_UNSUPPORTED_TOL:
            inference_ok = False
            notes.append(
                f"CR2 inference unavailable: under the identity working model, {100 * share:.3g}% "
                "of the variance of the effect estimate comes from residuals that the "
                "regression fits exactly within their subclass (for example a covariate cell "
                "with a single treated or control unit). The data carry no information about "
                "the variance of those observations, so no standard error can be estimated "
                "for that part, and if their variance differs from the others the missing "
                "part can be much larger than this share. The point estimate is returned "
                "without a standard error. Coarsen or drop the sparse covariate, use "
                "interaction=False, or match with more units per cell")
        elif not np.isfinite(df_t) or df_t <= 0:
            inference_ok = False
            notes.append("CR2 Satterthwaite degrees of freedom are undefined; inference is "
                         "unavailable")
        elif not (1 - 1e-6 <= df_t <= rank_q * (1 + 1e-6)):
            # the Satterthwaite df of a positive semidefinite quadratic form lies between 1
            # and its rank; a value outside indicates numerical failure
            inference_ok = False
            notes.append(f"CR2 Satterthwaite degrees of freedom ({df_t:.4g}) fall outside the "
                         f"possible range [1, {rank_q}]; this indicates a numerical failure, "
                         "and inference is unavailable")
        elif df_t < LOW_DF:
            notes.append(f"CR2 Satterthwaite degrees of freedom are very small ({df_t:.2f}) "
                         f"although there are {len(uniq)} subclasses: a few subclasses carry "
                         "most of the information about the effect, so the t interval is wide "
                         "and its calibration depends on the design")
    else:
        V = _vcov(X, w, resid, vcov, clusters, notes)

    est = float(cvec @ beta)
    var = float(cvec @ V @ cvec)
    scale = float(np.abs(cvec) @ np.abs(V) @ np.abs(cvec))
    tol = 1e-10 * scale if scale > 0 else 0.0
    if var < -tol:
        notes.append(f"the estimated variance of the contrast is negative ({var:.3g}); "
                     "inference is unavailable (often a sign of too few clusters in a "
                     "multiway clustering)")
        se = np.nan
    elif var <= tol:
        notes.append("the estimated standard error is zero; inference is unavailable")
        se = np.nan
    else:
        se = float(np.sqrt(var)) if inference_ok else np.nan
    if vcov == "CR2" and inference_ok and unsupported.any():
        notes.append("CR2 standard errors unavailable for unsupported coefficients: " +
                     ", ".join(str(name) for name, bad in zip(names, unsupported) if bad))
    for t in notes:
        warnings.warn(t, UserWarning, stacklevel=2)
    ok_se = np.isfinite(se) and se > 0
    z = est / se if ok_se else np.nan
    if vcov == "CR2":
        # CR2: t reference distribution with Satterthwaite degrees of freedom (never normal)
        okdf = df_t is not None and np.isfinite(df_t) and df_t > 0
        pval = float(2 * stats.t.sf(abs(z), df_t)) if ok_se and okdf else np.nan
        q = stats.t.ppf(1 - (1 - conf_level) / 2, df_t) if okdf else np.nan
    else:
        pval = float(2 * stats.norm.sf(abs(z))) if ok_se else np.nan
        q = stats.norm.ppf(1 - (1 - conf_level) / 2)

    # coefficient table and contrast in the parametrization of the original covariates
    beta_o = Lmap @ beta
    V_o = Lmap @ V @ Lmap.T
    c_o = np.linalg.solve(Lmap.T, cvec)
    bse = np.sqrt(np.clip(np.diag(V_o), 0, None))
    if vcov == "CR2":
        bse[unsupported | ~np.isfinite(bse) | (bse <= 0)] = np.nan
        if not inference_ok or not ok_se:
            # A coefficient may be another presentation of the rejected effect.
            bse[:] = np.nan
    coef = pd.DataFrame({"estimate": beta_o, "std_error": bse}, index=names)

    return EffectResult(estimate=est, std_error=se, statistic=float(z), p_value=pval,
                        conf_low=est - q * se, conf_high=est + q * se, conf_level=conf_level,
                        estimand=estimand, outcome=outcome, treatment=tname, vcov=vcov,
                        cluster=cluster, n=n, n_treated=int((a == 1).sum()),
                        n_control=int((a == 0).sum()), covariates=cov_names,
                        interaction=interaction, coefficients=coef,
                        contrast=pd.Series(c_o, index=names), n_clusters=n_clusters,
                        df_resid=int(n - X.shape[1]), df=df_t, notes=notes,
                        diagnostics=diagnostics)
