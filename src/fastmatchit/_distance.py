"""Propensity score / distance estimation (MatchIt's `distance=` options)."""
from __future__ import annotations

from ._threads import get_num_threads as _get_threads
import warnings
import numpy as np
import pandas as pd
from scipy import optimize, special

from ._glm import glm_binomial
from . import _design as D

MATCHIT_DISTANCES = ("mahalanobis", "robust_mahalanobis", "euclidean", "scaled_euclidean")
PS_MODELS = ("glm", "cbps", "gam", "nnet", "rpart", "bart", "randomforest",
             "elasticnet", "lasso", "ridge", "gbm")
LINKS = ("logit", "probit", "cloglog", "log", "cauchit")


def process_distance(distance, method):
    """Normalize the `distance` argument. Returns (kind, value, link)."""
    if distance is None:
        if method is not None and method not in ("cem", "exact", "cardinality"):
            raise ValueError(f"`distance` cannot be None with method = '{method}'")
        return None, None, None
    if isinstance(distance, str):
        d = distance.lower()
        if d in ("cauchit", "cloglog", "linear.cloglog", "linear.log", "linear.logit",
                 "linear.probit", "linear.cauchit", "log", "probit", "logit"):
            return "glm", "glm", d
        if d in ("gamcloglog", "gamlog", "gamlogit", "gamprobit"):
            return "gam", "gam", d[3:]
        if d == "glmnet":
            return "elasticnet", "elasticnet", None
        if d in MATCHIT_DISTANCES:
            if method == "subclass":
                raise ValueError(f"`distance` cannot be '{d}' with method = 'subclass'")
            return "metric", d, None
        if d in PS_MODELS:
            return d, d, None
        raise ValueError(f"'{distance}' is not an allowable value for `distance`")
    arr = np.asarray(distance, dtype=float)
    if arr.ndim == 1:
        return "user", arr, None
    if arr.ndim == 2:
        if method not in ("nearest", "optimal", "full"):
            raise ValueError(f"`distance` cannot be supplied as a matrix with method = '{method}'")
        return "matrix", arr, None
    raise ValueError("`distance` must be a string, vector or matrix")


def _linear(link):
    if link is not None and link.startswith("linear."):
        return True, link[len("linear."):]
    return False, link


def estimate_ps(kind, link, formula_rhs, data, treat, s_weights=None, estimand="ATT",
                options=None, verbose=False):
    """Estimate the propensity score; returns (distance, model)."""
    options = dict(options or {})
    link = options.pop("link", link) or "logit"
    linear, base_link = _linear(link)
    fn = {
        "glm": _ps_glm, "gam": _ps_gam, "gbm": _ps_gbm, "elasticnet": _ps_glmnet,
        "lasso": _ps_lasso, "ridge": _ps_ridge, "rpart": _ps_rpart,
        "randomforest": _ps_rf, "nnet": _ps_nnet, "cbps": _ps_cbps, "bart": _ps_bart,
    }[kind]
    return fn(formula_rhs=formula_rhs, data=data, treat=treat, s_weights=s_weights,
              link=base_link, linear=linear, estimand=estimand, options=options)


# ---------------------------------------------------------------- GLM

def _glm_warnings(res):
    """The warnings R's glm.fit gives, so problems in the score model are visible."""
    if getattr(res, "separating_indicator", False):
        warnings.warn("Cauchit: a binary predictor is positive in only one treatment group "
                      "(separation). Numerical convergence does not imply finite maximum "
                      "likelihood coefficients. Check overlap.", RuntimeWarning, stacklevel=4)
    if not res.converged:
        warnings.warn("glm: algorithm did not converge", RuntimeWarning, stacklevel=4)
    eps = 10 * np.finfo(float).eps
    mu = np.asarray(res.fitted_values)
    if (mu > 1 - eps).any() or (mu < eps).any():
        warnings.warn("glm: fitted probabilities numerically 0 or 1 occurred (possible "
                      "separation)", RuntimeWarning, stacklevel=4)
    if getattr(res, "ill_conditioned", False):
        warnings.warn("glm: the design is ill conditioned or rank deficient; an orthogonal "
                      "(SVD/QR) solver was used and aliased terms are not identified",
                      RuntimeWarning, stacklevel=4)


def _ps_glm(formula_rhs, data, treat, s_weights, link, linear, options, **_):
    des = D.simple_design(formula_rhs, data, intercept=True)
    if des is not None and des.n * des.ncol > 125_000_000:   # design over ~1 GB
        from ._glm import glm_binomial_blocked
        res = glm_binomial_blocked(des, treat, weights=s_weights, link=link or "logit",
                                   maxit=options.get("maxit", 25),
                                   epsilon=options.get("epsilon", 1e-8))
        res.columns = [D._clean_name(c) for c in res.columns]
        _glm_warnings(res)
        d = res.linear_predictors if linear else res.fitted_values
        return np.asarray(d, float), res
    X, cols = D.model_matrix_array(formula_rhs, data, full_rank=True, intercept=True)
    res = glm_binomial(X, treat, weights=s_weights, link=link or "logit",
                       maxit=options.get("maxit", 25), epsilon=options.get("epsilon", 1e-8),
                       columns=cols, overwrite_x=True)
    del X
    _glm_warnings(res)
    d = res.linear_predictors if linear else res.fitted_values
    return np.asarray(d, float), res


# ---------------------------------------------------------------- GAM (penalized splines)

def _bspline_basis(x, k=10, degree=3):
    from scipy.interpolate import BSpline
    x = np.asarray(x, float)
    nint = max(k - degree, 1)
    lo, hi = x.min(), x.max()
    if hi <= lo:
        return np.zeros((len(x), 0))
    inner = np.quantile(x, np.linspace(0, 1, nint + 1))
    inner = np.unique(inner)
    if len(inner) < 2:
        inner = np.array([lo, hi])
    t = np.r_[[inner[0]] * degree, inner, [inner[-1]] * degree]
    nb = len(t) - degree - 1
    B = np.zeros((len(x), nb))
    for j in range(nb):
        c = np.zeros(nb)
        c[j] = 1
        B[:, j] = BSpline(t, c, degree, extrapolate=True)(x)
    return B


class GAMResult:
    def __init__(self, coef, eta, mu, lam, edf, link):
        self.coef, self.linear_predictors, self.fitted_values = coef, eta, mu
        self.lam, self.edf, self.link = lam, edf, link

    def __repr__(self):
        return f"<GAM binomial({self.link}) edf={self.edf:.2f} lambda={self.lam}>"


def _ps_gam(formula_rhs, data, treat, s_weights, link, linear, options, **_):
    fake, smooths = D.extract_smooth_terms(formula_rhs)
    parametric = D.model_matrix(fake if fake else "1", data, full_rank=True, intercept=True)
    smooth_vars = set()
    blocks, pens = [], []
    for s in smooths:
        k = int(s["kw"].get("k", 10))
        for v in s["vars"]:
            smooth_vars.add(v)
            x = D.model_frame(v, data).iloc[:, 0].astype(float).values
            B = _bspline_basis(x, k=k)
            # identifiability: center columns, drop one
            B = B - B.mean(axis=0)
            B = B[:, 1:]
            nb = B.shape[1]
            Dm = np.diff(np.eye(nb + 1), n=2, axis=0)[:, 1:] if nb > 2 else np.eye(nb)
            blocks.append(B)
            pens.append(Dm.T @ Dm)
    # drop linear columns duplicated by smooths (keep linear term: spline includes it via B-spline span)
    X0 = parametric.values
    if blocks:
        X = np.hstack([X0] + blocks)
    else:
        X = X0
    p0 = X0.shape[1]
    sizes = [b.shape[1] for b in blocks]
    w = np.ones(len(treat)) if s_weights is None else np.asarray(s_weights, float)
    y = np.asarray(treat, float)
    from ._glm import Link, _binom_dev
    L = Link(link or "logit")
    n = len(y)
    scale = np.std(X, axis=0)
    scale[scale < 1e-12] = 1.0

    def fit(lams):
        S = np.zeros((X.shape[1], X.shape[1]))
        o = p0
        for lam, P, sz in zip(lams, pens, sizes):
            S[o:o + sz, o:o + sz] = lam * P
            o += sz
        mu = (w * y + 0.5) / (w + 1)
        eta = L.linkfun(mu)
        beta = np.zeros(X.shape[1])
        dev_old = np.inf
        for _ in range(50):
            mue = L.mu_eta(eta)
            var = mu * (1 - mu)
            z = eta + (y - mu) / mue
            ww = w * mue ** 2 / var
            A = (X * ww[:, None]).T @ X + S + 1e-10 * np.eye(X.shape[1])
            beta = np.linalg.solve(A, (X * ww[:, None]).T @ z)
            eta = X @ beta
            mu = L.linkinv(eta)
            dev = _binom_dev(y, mu, w)
            if abs(dev - dev_old) / (abs(dev) + 0.1) < 1e-8:
                break
            dev_old = dev
        F = np.linalg.solve(A, (X * ww[:, None]).T @ X)
        edf = np.trace(F)
        ubre = dev / n + 2 * edf / n - 1
        return ubre, beta, eta, mu, edf

    if blocks:
        grid = 10.0 ** np.arange(-3, 7, 0.5)
        lams = [1.0] * len(blocks)
        best = None
        for _sweep in range(2):
            for j in range(len(blocks)):
                scores = []
                for g in grid:
                    l2 = list(lams)
                    l2[j] = g
                    scores.append((fit(l2)[0], g))
                lams[j] = min(scores)[1]
        best = fit(lams)
    else:
        lams = []
        best = fit([])
    _, beta, eta, mu, edf = best
    res = GAMResult(beta, eta, mu, lams, edf, link)
    return np.asarray(eta if linear else mu, float), res


# ---------------------------------------------------------------- glmnet-like penalized logistic

def _ps_glmnet(formula_rhs, data, treat, s_weights, link, linear, options, alpha=None, **_):
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold
    alpha = options.pop("alpha", 0.5) if alpha is None else alpha
    s_rule = options.pop("s", "lambda.1se")
    nfolds = int(options.pop("nfolds", 10))
    nlambda = int(options.pop("nlambda", 40))
    seed = options.pop("seed", 0)
    if link not in (None, "logit"):
        warnings.warn("elastic-net distance supports the logit link only; using logit", RuntimeWarning)
    X = D.model_matrix(formula_rhs, data, full_rank=True, intercept=False).values
    mu_x, sd_x = X.mean(0), X.std(0)
    sd_x[sd_x < 1e-12] = 1
    Xs = (X - mu_x) / sd_x
    y = np.asarray(treat, int)
    n = len(y)
    w = np.ones(n) if s_weights is None else np.asarray(s_weights, float)
    # lambda path as in glmnet (lambda_max from gradient at null)
    p1 = np.average(y, weights=w)
    grad = np.abs(Xs.T @ (w * (y - p1))) / w.sum()
    lam_max = grad.max() / max(alpha, 1e-3)
    lams = lam_max * np.logspace(0, -4 if n > X.shape[1] else -2, nlambda)

    def make(lam, warm=False):
        C = 1.0 / (lam * w.sum())
        if alpha >= 1:
            return LogisticRegression(l1_ratio=1.0, C=C, solver="saga", max_iter=2000, tol=1e-4,
                                      warm_start=warm)
        if alpha <= 0:
            return LogisticRegression(C=C, solver="lbfgs", max_iter=2000, warm_start=warm)
        return LogisticRegression(l1_ratio=alpha, C=C, solver="saga", max_iter=2000, tol=1e-4,
                                  warm_start=warm)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        skf = StratifiedKFold(n_splits=nfolds, shuffle=True, random_state=seed)
        cvdev = np.zeros((nfolds, len(lams)))
        for f, (tr, te) in enumerate(skf.split(Xs, y)):
            m = make(lams[0], warm=True)
            for j, lam in enumerate(lams):
                m.set_params(C=1.0 / (lam * w.sum()))
                m.fit(Xs[tr], y[tr], sample_weight=w[tr])
                p = np.clip(m.predict_proba(Xs[te])[:, 1], 1e-10, 1 - 1e-10)
                cvdev[f, j] = -2 * np.average(y[te] * np.log(p) + (1 - y[te]) * np.log(1 - p), weights=w[te])
        cvm = cvdev.mean(0)
        cvsd = cvdev.std(0, ddof=1) / np.sqrt(nfolds)
        jmin = int(np.argmin(cvm))
        if s_rule == "lambda.min":
            jsel = jmin
        else:
            ok = np.where(cvm <= cvm[jmin] + cvsd[jmin])[0]
            jsel = int(ok.min())  # largest lambda within 1 SE
        model = make(lams[jsel]).fit(Xs, y, sample_weight=w)
    eta = model.decision_function(Xs)
    model.lambda_ = lams[jsel]
    model.lambdas_ = lams
    model.cvm_ = cvm
    return (eta if linear else special.expit(eta)), model


def _ps_lasso(options, **kw):
    options.pop("alpha", None)
    return _ps_glmnet(options=options, alpha=1.0, **kw)


def _ps_ridge(options, **kw):
    options.pop("alpha", None)
    return _ps_glmnet(options=options, alpha=0.0, **kw)


# ---------------------------------------------------------------- GBM

def _ps_gbm(formula_rhs, data, treat, s_weights, link, linear, options, **_):
    from sklearn.ensemble import HistGradientBoostingClassifier
    X = D.model_matrix(formula_rhs, data, full_rank=True, intercept=False).values
    y = np.asarray(treat, int)
    n_trees = int(options.pop("n.trees", options.pop("n_trees", 10000)))
    depth = int(options.pop("interaction.depth", options.pop("interaction_depth", 3)))
    shrink = float(options.pop("shrinkage", 0.01))
    cv_folds = int(options.pop("cv.folds", options.pop("cv_folds", 5)))
    seed = options.pop("seed", 0)
    # choose the number of trees by held-out deviance with early stopping (like gbm.perf),
    # then refit on all data with that many trees
    w = None if s_weights is None else np.asarray(s_weights, float)
    common = dict(learning_rate=shrink, max_depth=depth, max_leaf_nodes=2 ** depth,
                  min_samples_leaf=10, l2_regularization=0.0, random_state=seed)
    patience = int(options.pop("n_iter_no_change", 200))
    if cv_folds > 1:
        probe = HistGradientBoostingClassifier(max_iter=n_trees, early_stopping=True,
                                               validation_fraction=1.0 / cv_folds,
                                               n_iter_no_change=patience, scoring="loss",
                                               tol=0.0, **common)
        probe.fit(X, y, sample_weight=w)
        vs = np.asarray(probe.validation_score_)
        best = max(1, int(np.argmax(vs)))  # validation_score_[0] is before any tree
    else:
        best = n_trees
    common["early_stopping"] = False
    model = HistGradientBoostingClassifier(max_iter=best, **common)
    model.fit(X, y, sample_weight=w)
    model.best_iteration_ = best
    raw = model.decision_function(X)
    return (raw if linear else special.expit(raw)), model


# ---------------------------------------------------------------- trees, forests, nets

def _ps_rpart(formula_rhs, data, treat, s_weights, options, **_):
    from sklearn.tree import DecisionTreeClassifier
    X = D.model_matrix(formula_rhs, data, full_rank=True, intercept=False).values
    y = np.asarray(treat, int)
    minsplit = int(options.pop("minsplit", 20))
    minbucket = int(options.pop("minbucket", round(minsplit / 3)))
    cp = float(options.pop("cp", 0.01))
    maxdepth = int(options.pop("maxdepth", 30))
    m = DecisionTreeClassifier(min_samples_split=minsplit, min_samples_leaf=minbucket,
                               max_depth=maxdepth, random_state=options.pop("seed", 0))
    path = m.cost_complexity_pruning_path(X, y, sample_weight=s_weights)
    # rpart cp is relative to root misclassification; map to gini alphas approximately
    root_imp = path.impurities[-1]
    alpha = cp * root_imp
    m.set_params(ccp_alpha=alpha)
    m.fit(X, y, sample_weight=s_weights)
    return m.predict_proba(X)[:, 1], m


def _ps_rf(formula_rhs, data, treat, s_weights, options, **_):
    from sklearn.ensemble import RandomForestClassifier
    X = D.model_matrix(formula_rhs, data, full_rank=True, intercept=False).values
    y = np.asarray(treat, int)
    ntree = int(options.pop("ntree", 500))
    mtry = options.pop("mtry", None)
    nodesize = int(options.pop("nodesize", 1))
    m = RandomForestClassifier(n_estimators=ntree,
                               max_features=("sqrt" if mtry is None else int(mtry)),
                               min_samples_leaf=nodesize, oob_score=True, bootstrap=True,
                               n_jobs=options.pop("n_jobs", None) or _get_threads(),
                               random_state=options.pop("seed", 0))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m.fit(X, y, sample_weight=s_weights)
    p = m.oob_decision_function_[:, 1]  # out-of-bag votes, as predict(rf, type = "prob")
    p = np.where(np.isfinite(p), p, m.predict_proba(X)[:, 1])
    return p, m


def _ps_nnet(formula_rhs, data, treat, s_weights, options, **_):
    from sklearn.neural_network import MLPClassifier
    if "size" not in options:
        raise ValueError("distance = 'nnet' requires `distance_options={'size': k}` (hidden units)")
    X = D.model_matrix(formula_rhs, data, full_rank=True, intercept=False).values
    y = np.asarray(treat, int)
    m = MLPClassifier(hidden_layer_sizes=(int(options.pop("size")),), activation="logistic",
                      solver="lbfgs", alpha=float(options.pop("decay", 0.0)) + 1e-8,
                      max_iter=int(options.pop("maxit", 100)),
                      random_state=options.pop("seed", 0))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m.fit(X, y)
    return m.predict_proba(X)[:, 1], m


# ---------------------------------------------------------------- CBPS (Imai & Ratkovic 2014)

class CBPSResult:
    def __init__(self, coef, fitted, J, method, converged):
        self.coefficients, self.fitted_values, self.J = coef, fitted, J
        self.method, self.converged = method, converged

    def __repr__(self):
        return f"<CBPS ({self.method}) J={self.J:.4g}>"


def _ps_cbps(formula_rhs, data, treat, s_weights, linear, estimand, options, **_):
    X = D.model_matrix(formula_rhs, data, full_rank=True, intercept=True).values
    ATT = options.pop("ATT", {"ATT": 1, "ATC": 2}.get(estimand, 0))
    over = options.pop("over", True)
    method = options.pop("method", "over" if over else "exact")
    res = cbps_binary(np.asarray(treat, float), X, ATT=ATT, method=method,
                      sample_weights=s_weights)
    p = res.fitted_values
    return (special.logit(p) if linear else p), res


def cbps_binary(treat, X, ATT=1, method="over", sample_weights=None, probs_min=1e-6,
                twostep=True):
    n = len(treat)
    sw = np.ones(n) if sample_weights is None else np.asarray(sample_weights, float)
    sw = sw / sw.mean()
    t = treat.copy()
    if ATT == 2:
        t = 1 - t
    # orthonormalize design (as CBPS does via SVD)
    keep = (X.std(0) > 0)
    keep[0] = True
    Xk = X[:, keep]
    U, s, Vt = np.linalg.svd(Xk, full_matrices=False)
    Xo = U[:, s > 1e-10 * s[0]] * np.sqrt(n)
    k = Xo.shape[1]

    def probs(beta):
        return np.clip(special.expit(Xo @ beta), probs_min, 1 - probs_min)

    def wfun(beta, p):
        if ATT:
            nt = sw[t == 1].sum()
            return n / nt * (t - p) / (1 - p)
        return 1.0 / (p - 1 + t)

    XtX_inv = np.linalg.pinv((Xo * sw[:, None]).T @ Xo)

    def Vinv(beta):
        p = probs(beta)
        if not ATT:
            X1 = sw[:, None] * Xo * np.sqrt((1 - p) * p)[:, None]
            X2 = sw[:, None] * Xo * np.sqrt(1 / (p * (1 - p)))[:, None]
            X11 = sw[:, None] * Xo
            V = np.block([[X1.T @ X1, X11.T @ X11], [X11.T @ X11, X2.T @ X2]]) / n
        else:
            nt = t.sum()
            X1 = sw[:, None] * Xo * np.sqrt((1 - p) * p)[:, None]
            X2 = sw[:, None] * Xo * np.sqrt(p / (1 - p))[:, None]
            X11 = sw[:, None] * Xo * np.sqrt(p)[:, None]
            V = np.block([[X1.T @ X1, X11.T @ X11 * n / nt],
                          [X11.T @ X11 * n / nt, X2.T @ X2 * n ** 2 / nt ** 2]]) / n
        return np.linalg.pinv(V)

    def gbar(beta):
        p = probs(beta)
        w = wfun(beta, p)
        wdel = (sw[:, None] * Xo).T @ w / n
        return np.r_[(sw[:, None] * Xo).T @ (t - p) / n, wdel], wdel

    def bal_loss(beta):
        _, wdel = gbar(beta)
        return float(wdel @ XtX_inv @ wdel) * n

    # init from logistic regression
    g = glm_binomial(Xo, t, weights=sw)
    beta0 = np.linalg.lstsq(Xo, g.linear_predictors, rcond=None)[0]
    invV0 = Vinv(beta0) if twostep else None

    def gmm_loss(beta):
        gb, _ = gbar(beta)
        iv = invV0 if twostep else Vinv(beta)
        return float(gb @ iv @ gb)

    a = optimize.minimize_scalar(lambda a: gmm_loss(beta0 * a), bounds=(0.8, 1.1), method="bounded").x
    beta0 = beta0 * a
    if twostep:
        invV0 = Vinv(beta0)
    opt_bal = optimize.minimize(bal_loss, beta0, method="BFGS")
    if method == "exact":
        best = opt_bal
    else:
        o1 = optimize.minimize(gmm_loss, beta0, method="BFGS")
        o2 = optimize.minimize(gmm_loss, opt_bal.x, method="BFGS")
        best = o1 if o1.fun < o2.fun else o2
    p = probs(best.x)
    if ATT == 2:
        p = 1 - p
    return CBPSResult(best.x, p, gmm_loss(best.x), method, best.success)


# ---------------------------------------------------------------- BART (probit, Chipman et al.)

def _ps_bart(formula_rhs, data, treat, s_weights, linear, options, **_):
    from ._bart import bart_probit
    X = D.model_matrix(formula_rhs, data, full_rank=True, intercept=False).values
    res = bart_probit(X, np.asarray(treat, int),
                      n_trees=int(options.pop("n.trees", options.pop("n_trees", 75))),
                      n_burn=int(options.pop("n.burn", options.pop("n_burn", 500))),
                      n_samples=int(options.pop("n.samples", options.pop("n_samples", 1000))),
                      n_chains=int(options.pop("n.chains", options.pop("n_chains", 4))),
                      seed=int(options.pop("seed", 0)))
    from scipy.stats import norm
    eta = res.eta_mean
    p = res.p_mean
    return (norm.ppf(np.clip(p, 1e-12, 1 - 1e-12)) if linear else p), res


# ---------------------------------------------------------------- metric transforms

def _pooled_cov(X, t, w=None):
    Xc = X.copy()
    groups = np.unique(t)
    if w is None:
        for g in groups:
            m = t == g
            Xc[m] -= Xc[m].mean(0)
        n = X.shape[0]
        return np.cov(Xc, rowvar=False).reshape(X.shape[1], X.shape[1]) * (n - 1) / (n - len(groups))
    for g in groups:
        m = t == g
        Xc[m] -= np.average(Xc[m], axis=0, weights=w[m])
    return _cov_wt(Xc, w)


def _cov_wt(X, w):
    w = w / w.sum()
    mu = w @ X
    Xc = X - mu
    return (Xc * w[:, None]).T @ Xc / (1 - np.sum(w ** 2))


def _pooled_sd(X, t, w=None, bin_var=None, contribution="proportional"):
    """R MatchIt pooled_sd()."""
    X = np.asarray(X, float)
    if X.ndim == 1:
        X = X[:, None]
    t = np.asarray(t)
    groups = pd.unique(t)
    n = X.shape[0]
    out = np.zeros(X.shape[1])
    for j in range(X.shape[1]):
        x = X[:, j].copy()
        b = bool(np.all((x == 0) | (x == 1))) if bin_var is None else bool(np.atleast_1d(bin_var)[j] if np.ndim(bin_var) else bin_var)
        if contribution == "equal":
            out[j] = np.sqrt(np.mean([_wvar(x[t == g], b, None if w is None else w[t == g]) for g in groups]))
            continue
        if b:
            v = 0.0
            for g in groups:
                m = t == g
                if w is None:
                    sxi, ni = x[m].sum(), m.sum()
                    v += sxi * (1 - sxi / ni) / n
                else:
                    sxi, ni = (x[m] * w[m]).sum(), w[m].sum()
                    v += sxi * (1 - sxi / ni) / w.sum()
            out[j] = np.sqrt(v)
            continue
        if w is None:
            for g in groups:
                m = t == g
                x[m] -= x[m].mean()
            out[j] = np.sqrt(np.sum(x ** 2) / (n - len(groups)))
        else:
            for g in groups:
                m = t == g
                x[m] -= np.average(x[m], weights=w[m])
            w_ = w / w.sum()
            out[j] = np.sqrt(np.sum(w_ * x ** 2) / (1 - np.sum(w_ ** 2)))
    return out


def _wvar(x, bin_var=None, w=None):
    x = np.asarray(x, float)
    if w is None:
        w = np.ones(len(x))
    if bin_var is None:
        bin_var = bool(np.all((x == 0) | (x == 1)))
    w = w / w.sum()
    mx = np.sum(w * x)
    if bin_var:
        return mx * (1 - mx)
    return np.sum(w * (x - mx) ** 2) / (1 - np.sum(w ** 2))


def _ginv(S, tol=1e-8):
    U, d, Vt = np.linalg.svd(S)
    pos = d > max(tol * d[0], 0)
    return (Vt[pos].T / d[pos]) @ U[:, pos].T


def _inv_or_ginv(S):
    # R: solve() if det > 1e-8 and the system is not computationally singular, else ginv
    det = np.linalg.det(S)
    if det > 1e-8 and 1.0 / np.linalg.cond(S) > np.finfo(float).eps:
        try:
            return np.linalg.inv(S)
        except np.linalg.LinAlgError:
            pass
    return _ginv(S)


def _mahalanobize(X, inv_var):
    """X %*% t(chol(inv_var, pivot = TRUE)[, order(pivot)]) as in MatchIt, so that
    Euclidean distance on the result is the Mahalanobis distance (columns match R's)."""
    from scipy.linalg import lapack
    A = np.array((inv_var + inv_var.T) / 2, dtype=float, order="F")
    U, piv, rank, info = lapack.dpstrf(A, lower=0)
    U = np.triu(U)
    piv = piv - 1
    if rank < A.shape[0]:
        # rank-deficient: keep the factored leading rows only
        U[rank:, :] = 0.0
    inv = np.argsort(piv)
    M = U[:, inv].T
    # X @ M with the terms added in the same order for every row, so that units with the
    # same covariates get identical transformed values (BLAS may round rows differently)
    Z = np.zeros((X.shape[0], M.shape[1]))
    for j in range(X.shape[1]):
        Z += np.outer(X[:, j], M[j])
    return Z


def transform_covariates(X, method="mahalanobis", treat=None, s_weights=None, discarded=None):
    """Transform covariates so that Euclidean distance equals the requested metric."""
    X = np.asarray(X, float)
    if X.ndim == 1:
        X = X[:, None]
    n = X.shape[0]
    if discarded is None:
        discarded = np.zeros(n, bool)
    keep = ~discarded
    rng = X.max(0) - X.min(0)
    nov = rng < np.sqrt(np.finfo(float).eps)
    if nov.all():
        return X[:, :1].copy()
    X = X[:, ~nov]
    sw = None if s_weights is None else np.asarray(s_weights, float)
    if method == "mahalanobis":
        Xs = (X - X.mean(0)) / X.std(0, ddof=1)
        if treat is not None:
            V = _pooled_cov(Xs[keep], np.asarray(treat)[keep], None if sw is None else sw[keep])
        elif sw is None:
            V = np.cov(Xs[keep], rowvar=False)
        else:
            V = _cov_wt(Xs[keep], sw[keep])
        V = np.atleast_2d(V)
        return _mahalanobize(Xs, _inv_or_ginv(V))
    if method == "robust_mahalanobis":
        from scipy.stats import rankdata
        Xr = np.zeros_like(X)
        for j in range(X.shape[1]):
            Xr[keep, j] = rankdata(X[keep, j])
        Vr = np.atleast_2d(np.cov(Xr[keep], rowvar=False) if sw is None else _cov_wt(Xr[keep], sw[keep]))
        mult = np.std(np.arange(1, keep.sum() + 1), ddof=1) / np.sqrt(np.diag(Vr))
        Vr = Vr * np.outer(mult, mult)
        return _mahalanobize(Xr, _inv_or_ginv(Vr))
    if method == "scaled_euclidean":
        if treat is not None:
            sds = _pooled_sd(X[keep], np.asarray(treat)[keep], None if sw is None else sw[keep])
        else:
            sds = np.sqrt([_wvar(X[keep, j], None, None if sw is None else sw[keep]) for j in range(X.shape[1])])
        return X / sds
    if method == "euclidean":
        return X.copy()
    raise ValueError(method)
