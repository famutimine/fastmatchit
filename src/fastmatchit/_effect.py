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

_VCOV_TYPES = ("cluster", "HC0", "HC1", "HC2", "HC3", "const")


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
    notes: list = field(default_factory=list)

    def to_frame(self) -> pd.DataFrame:
        """One-row DataFrame with the estimate and its uncertainty."""
        lo, hi = _ci_labels(self.conf_level)
        return pd.DataFrame({"estimand": [self.estimand], "estimate": [self.estimate],
                             "std_error": [self.std_error], "z": [self.statistic],
                             "p_value": [self.p_value], lo: [self.conf_low], hi: [self.conf_high],
                             "n": [self.n]})

    def __repr__(self) -> str:
        lo, hi = _ci_labels(self.conf_level)
        if self.vcov == "cluster":
            se_txt = f"cluster-robust (HC1), clustered on {', '.join(self.cluster)}"
        elif self.vcov == "const":
            se_txt = "conventional (not robust)"
        else:
            se_txt = f"robust ({self.vcov})"
        adj = "none" if not self.covariates else (
            ("treatment x covariate interactions with " if self.interaction else "") +
            (", ".join(self.covariates) if len(self.covariates) <= 8
             else f"{len(self.covariates)} covariates"))
        p = "<0.001" if self.p_value < 0.001 else f"{self.p_value:.3f}"
        head = f"{'Estimand':<9}{'Estimate':>12}{'Std. Error':>12}{'z':>8}{'Pr(>|z|)':>10}{lo:>12}{hi:>12}"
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


def _cluster_sums(X, u, codes, G):
    """For each cluster g, sum over its rows of u_i x_i (a G x k matrix)."""
    k = X.shape[1]
    S = np.zeros((G, k))
    for j in range(k):
        S[:, j] = np.bincount(codes, weights=X[:, j] * u, minlength=G)
    return S


MIN_CLUSTERS_WARN = 20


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
    vcov : {"auto", "cluster", "HC0", "HC1", "HC2", "HC3", "const"}
        Standard error type. ``"auto"`` clusters on the subclass (matched pair or set) when
        one is available and matching was without replacement, clusters on subclass and id
        for ``get_matches()`` output, and uses HC3 otherwise, as the MatchIt vignette advises.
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
    X = np.empty((n, len(names)), order="F")
    X[:, 0] = 1.0
    X[:, 1] = a
    k0 = Xc.shape[1]
    if k0:
        X[:, 2:2 + k0] = Xc
        if interaction:
            np.multiply(Xc, a[:, None], out=X[:, 2 + k0:])
    # difference of the treated and control designs, averaged over the target group:
    # zero for the intercept and covariates, one for the treatment, covariate means for
    # the interactions (g-computation is linear in the coefficients)
    target = {"ATT": a == 1, "ATC": a == 0, "ATE": np.ones(n, bool)}[estimand]
    wt = w[target] / w[target].sum()
    c_full = np.zeros(len(names))
    c_full[1] = 1.0
    if k0 and interaction:
        c_full[2 + k0:] = wt @ Xc[target]
    del Xc
    large = X.size > _LARGE
    if large:
        A = _cross(X, w)
        keep = _keep_columns_gram(A)
    else:
        keep = _keep_columns(X * np.sqrt(w)[:, None])
    if 1 not in keep:
        raise ValueError("the treatment coefficient cannot be estimated (treatment is collinear "
                         "with the covariates)")
    if len(keep) < X.shape[1]:
        X = np.asfortranarray(X[:, keep])
    names = [names[j] for j in keep]
    cvec = c_full[keep]
    if large:
        A = A[np.ix_(keep, keep)]
        beta = np.linalg.solve(A, _cross_vec(X, w, y))
    else:
        sw = np.sqrt(w)
        beta, *_ = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)
    resid = y - X @ beta

    # standard error type
    if vcov == "auto":
        replace = bool(m.info.get("replace")) if hasattr(m, "info") else False
        if from_matches:
            vcov, cluster = "cluster", ["subclass", "id"]
        elif "subclass" in sub.columns and not replace and m.method != "subclass" \
                and sub["subclass"].notna().all():
            vcov, cluster = "cluster", ["subclass"]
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
    else:
        cluster = None
    notes = []
    n_clusters = None
    if clusters is not None:
        n_clusters = {c: int(clusters[c].nunique()) for c in clusters.columns}
        few = [c for c, g in n_clusters.items() if g < MIN_CLUSTERS_WARN]
        if few and min(n_clusters.values()) >= 2:
            notes.append(f"few clusters ({', '.join(f'{c}: {n_clusters[c]}' for c in few)}); "
                         "cluster-robust standard errors and normal intervals may be unreliable")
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
        se = float(np.sqrt(var))
    for t in notes:
        warnings.warn(t, UserWarning, stacklevel=2)
    ok_se = np.isfinite(se) and se > 0
    z = est / se if ok_se else np.nan
    pval = float(2 * stats.norm.sf(abs(z))) if ok_se else np.nan
    q = stats.norm.ppf(1 - (1 - conf_level) / 2)

    bse = np.sqrt(np.clip(np.diag(V), 0, None))
    coef = pd.DataFrame({"estimate": beta, "std_error": bse}, index=names)

    return EffectResult(estimate=est, std_error=se, statistic=float(z), p_value=pval,
                        conf_low=est - q * se, conf_high=est + q * se, conf_level=conf_level,
                        estimand=estimand, outcome=outcome, treatment=tname, vcov=vcov,
                        cluster=cluster, n=n, n_treated=int((a == 1).sum()),
                        n_control=int((a == 0).sum()), covariates=cov_names,
                        interaction=interaction, coefficients=coef,
                        contrast=pd.Series(cvec, index=names), n_clusters=n_clusters,
                        df_resid=int(n - X.shape[1]), notes=notes)
