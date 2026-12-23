"""The `matchit()` function and the `MatchIt` result object."""
from __future__ import annotations

import warnings
from types import SimpleNamespace

import numpy as np
import pandas as pd

from . import _design as D
from . import _distance as DIST
from ._weights import make_sum_to_n, mm_from_subclass

METHODS = ("exact", "cem", "nearest", "optimal", "full", "genetic", "subclass",
           "cardinality", "quick")

# Accept R-style dotted argument names in **kwargs
_ALIASES = {"min.controls": "min_controls", "max.controls": "max_controls",
            "reuse.max": "reuse_max", "unit.id": "unit_id", "min.n": "min_n",
            "k2k.method": "k2k_method", "std.tols": "std_tols", "omit.fraction": "omit_fraction",
            "mean.controls": "mean_controls", "pop.size": "pop_size",
            "max.generations": "max_generations", "wait.generations": "wait_generations",
            "distance.tolerance": "distance_tolerance", "fit.func": "fit_func"}


# method-specific keyword arguments accepted through **kwargs (after alias translation)
_METHOD_KWARGS = {
    None: set(),
    "nearest": {"reuse_max", "unit_id", "min_controls", "max_controls"},
    "optimal": {"min_controls", "max_controls", "tol"},
    "full": {"min_controls", "max_controls", "omit_fraction", "mean_controls", "tol"},
    "quick": set(),
    "genetic": {"use_genetic", "pop_size", "max_generations", "wait_generations", "min_weight",
                "max_weight", "starting_values", "ks", "hard_generation_limit"},
    "cem": {"cutpoints", "grouping", "k2k", "k2k_method", "mpower"},
    "exact": set(),
    "subclass": {"subclass", "min_n"},
    "cardinality": {"focal", "tols", "std_tols", "time", "solver"},
}
_ALL_KWARGS = set().union(*_METHOD_KWARGS.values()) | {"solver", "tol"}
_UNSUPPORTED = {
    "solver": "fastmatchit solves optimal and full matching with its own certified solver; "
              "R's optmatch solver choice does not apply. Remove `solver`.",
    "distance_tolerance": "`distance_tolerance` (genetic) is not supported.",
    "fit_func": "`fit_func` (genetic) is not supported; the default fit function is used.",
}


def _check_kwargs(method, kwargs):
    """Reject unknown or unsupported method-specific options and invalid values."""
    import difflib
    allowed = _METHOD_KWARGS[method]
    for k, v in kwargs.items():
        if k in allowed:
            continue
        if k in _UNSUPPORTED and not (k == "solver" and method == "cardinality"):
            raise TypeError(f"unsupported argument `{k}` for method = {method!r}: {_UNSUPPORTED[k]}")
        if k in _ALL_KWARGS:
            users = sorted(str(m) for m, s in _METHOD_KWARGS.items() if k in s)
            raise TypeError(f"argument `{k}` does not apply to method = {method!r} "
                            f"(it is used by: {', '.join(users)})")
        known = sorted(_ALL_KWARGS | set(_ALIASES) | {"caliper", "ratio", "replace", "estimand",
                                                       "exact", "mahvars", "antiexact", "discard"})
        close = difflib.get_close_matches(k, known, n=1, cutoff=0.75)
        hint = f" Did you mean `{close[0]}`?" if close else ""
        raise TypeError(f"unknown argument `{k}` for matchit(method={method!r}).{hint}")
    if "tol" in kwargs:
        tol = kwargs["tol"]
        if not (isinstance(tol, (int, float, np.floating, np.integer)) and np.isfinite(tol) and tol > 0):
            raise ValueError("`tol` must be a positive number")
        warnings.warn("`tol` is accepted for compatibility with R and has no effect: the solver "
                      "certifies the optimum to a fixed relative tolerance (see solver_info)",
                      UserWarning, stacklevel=3)
    if method == "cardinality" and "solver" in kwargs and kwargs["solver"] != "highs":
        raise ValueError(f"solver = {kwargs['solver']!r} is not available; only 'highs' is supported")
    for k in ("min_controls", "max_controls", "omit_fraction", "mean_controls", "reuse_max",
              "pop_size", "max_generations", "wait_generations", "min_n", "time"):
        if k in kwargs and kwargs[k] is not None:
            v = kwargs[k]
            if isinstance(v, bool) or not isinstance(v, (int, float, np.integer, np.floating)) or not np.isfinite(v) \
                    and not (k == "max_controls" and v == np.inf):
                raise ValueError(f"`{k}` must be a number")
            if v < 0 or (v == 0 and k not in ("min_controls", "omit_fraction")):
                raise ValueError(f"`{k}` must be positive")
    if "omit_fraction" in kwargs and kwargs["omit_fraction"] is not None and kwargs["omit_fraction"] >= 1:
        raise ValueError("`omit_fraction` must be in [0, 1)")
    if "omit_fraction" in kwargs and "mean_controls" in kwargs and kwargs["mean_controls"] is not None \
            and kwargs["omit_fraction"] is not None:
        warnings.warn("`omit_fraction` is ignored when `mean_controls` is specified", UserWarning,
                      stacklevel=3)


def matchit(formula, data=None, method="nearest", distance="glm", link="logit",
            distance_options=None, estimand="ATT", exact=None, mahvars=None, antiexact=None,
            discard="none", reestimate=False, s_weights=None, replace=False, m_order=None,
            caliper=None, std_caliper=True, ratio=1, verbose=False, include_obj=False,
            normalize=True, random_state=None, **kwargs):
    """Match treated and control units (a Python port of R's ``MatchIt::matchit()``).

    Parameters mirror R's MatchIt (dots become underscores):

    formula : str
        ``"treat ~ x1 + x2 + C(group) + I(x1**2)"``.
    data : pandas.DataFrame
    method : {"nearest", "optimal", "full", "quick", "genetic", "cem", "exact",
              "cardinality", "subclass", None}
    distance : str | array | matrix
        "glm" (default), "gam", "gbm", "lasso", "ridge", "elasticnet", "rpart",
        "randomforest", "nnet", "cbps", "bart", link aliases ("probit", "linear.logit", ...),
        "mahalanobis", "robust_mahalanobis", "euclidean", "scaled_euclidean",
        a numeric vector (one value per unit), or an N1 x N0 / N x N distance matrix.
    estimand : "ATT" | "ATC" | "ATE"
    exact, mahvars, antiexact : list of column names or one-sided formula "~ a + b"
    discard : "none" | "both" | "control" | "treated" | boolean array
    caliper : float or dict, e.g. ``0.2`` or ``{"": 0.2, "age": 5}`` ("" = distance)
    replace : bool, allow controls to be reused
    s_weights : column name or one finite nonnegative weight per unit, with positive
        total weight in each treatment group
    ratio : int (or float with ``max_controls`` for variable-ratio matching)
    random_state : seed for any randomness (m_order="random", genetic, forests, ...)

    A supplied score vector and all caliper widths must be finite. Use None for no
    caliper. A distance matrix may use infinity to represent forbidden edges.

    Extra method-specific arguments (``min_controls``, ``max_controls``, ``reuse_max``,
    ``unit_id``, ``subclass``, ``min_n``, ``cutpoints``, ``grouping``, ``k2k``,
    ``k2k_method``, ``tols``, ``std_tols``, ``solver``, ``time``, ``pop_size``, ...)
    are passed through ``**kwargs``; R-style dotted names are accepted too.
    """
    kwargs = {_ALIASES.get(k, k).replace(".", "_"): v for k, v in kwargs.items()}
    if data is None:
        raise ValueError("`data` must be supplied")
    if not isinstance(data, pd.DataFrame):
        data = pd.DataFrame(data)
    rng = np.random.default_rng(random_state)
    call = dict(formula=formula, method=method, distance=distance if isinstance(distance, str) else "<user>",
                estimand=estimand, ratio=ratio, replace=replace, caliper=caliper)

    if method is not None:
        method = method.lower()
        if method not in METHODS:
            raise ValueError(f"method must be one of {METHODS} or None")
    _check_kwargs(method, kwargs)
    if not isinstance(replace, (bool, np.bool_)):
        raise ValueError("`replace` must be a boolean")
    options_used = dict(kwargs)

    lhs, rhs = D.split_formula(formula)
    rhs_expanded = D.expand_dot(lhs, rhs, data.columns)
    if rhs_expanded != rhs:
        rhs = rhs_expanded
        formula = f"{lhs} ~ {rhs}"
    if lhs not in data.columns:
        tr = D.model_frame(lhs, data).iloc[:, 0]
    else:
        tr = data[lhs]
    treat = D.check_treat(tr.values)
    n = len(treat)
    estimand = estimand.upper()

    # ignored inputs per method (as MatchIt's check.inputs)
    ign = _ignored_inputs(method, distance, mahvars, exact, antiexact, caliper, discard,
                          reestimate, replace, ratio, m_order, estimand)
    if "distance" in ign:
        distance = None
    if "mahvars" in ign:
        mahvars = None
    if "exact" in ign:
        exact = None
    if "antiexact" in ign:
        antiexact = None
    if "caliper" in ign:
        caliper = None
    if "discard" in ign:
        discard = "none"
    if "replace" in ign:
        replace = False
    if "m_order" in ign:
        m_order = None

    # replace / reuse
    reuse_max = 1
    if method == "nearest":
        rm = kwargs.pop("reuse_max", None)
        if rm is None:
            reuse_max = 2 ** 31 - 1 if replace else 1
        else:
            reuse_max = int(min(max(int(rm), 1), 2 ** 31 - 1))
        replace = reuse_max > 1

    # ratio
    min_controls = kwargs.pop("min_controls", None)
    max_controls = kwargs.pop("max_controls", None)
    ratio, min_controls, max_controls = _process_ratio(ratio, method, min_controls, max_controls)

    # sampling weights
    sw = None
    if s_weights is not None:
        if isinstance(s_weights, str):
            sw = np.asarray(data[s_weights], float)
        else:
            sw = np.asarray(s_weights, float)
        if sw.shape != (n,):
            raise ValueError("`s_weights` must be the same length as the treatment vector")
        if np.isnan(sw).any():
            raise ValueError("missing values are not allowed in `s_weights`")
        if not np.isfinite(sw).all() or (sw < 0).any():
            raise ValueError("`s_weights` must be finite and nonnegative")
        if any(not np.any(sw[treat == arm] > 0) for arm in (0, 1)):
            raise ValueError("`s_weights` need positive mass in each treatment group")

    # distance
    kind, dval, dlink = DIST.process_distance(distance, method)
    if method in ("exact", "cem", "cardinality"):
        kind, dval, dlink = None, None, None
    if dlink is not None:
        link = dlink
    is_full_mahalanobis = kind == "metric"
    metric = dval if is_full_mahalanobis else None

    # covariates (model frame)
    cov_rhs = rhs
    if kind == "gam":
        cov_rhs, _ = D.extract_smooth_terms(rhs)
    covs = D.model_frame(cov_rhs, data) if cov_rhs.strip() not in ("", "1") else pd.DataFrame(index=data.index)
    cem_ranges = {}
    if method == "cem" and n >= 65536:
        from ._exactcem import _numeric_ranges
        cem_ranges = _numeric_ranges(covs)
    for c in covs.columns:
        if c in cem_ranges:
            if not np.isfinite(cem_ranges[c]).all():
                raise ValueError(f"Missing and non-finite values are not allowed in the covariates: {c}")
            continue
        v = covs[c]
        if pd.api.types.is_numeric_dtype(v) and not np.all(np.isfinite(v.astype(float))):
            raise ValueError(f"Missing and non-finite values are not allowed in the covariates: {c}")
        if v.isna().any():
            raise ValueError(f"Missing values are not allowed in the covariates: {c}")

    exactcovs = D.variable_input(exact, data, "exact")
    mahcovs_fr = D.variable_input(mahvars, data, "mahvars")
    antiexactcovs = D.variable_input(antiexact, data, "antiexact")
    unit_id = kwargs.pop("unit_id", None)
    unit_id_codes = None
    if unit_id is not None:
        uf = D.variable_input(unit_id, data, "unit_id")
        unit_id_codes = D.exact_codes(uf)

    # estimate distance
    model = None
    ps = None
    dmat = None
    dist_opts = dict(distance_options or {})
    seed_opt = None if random_state is None else int(rng.integers(2 ** 31 - 1))
    if kind in DIST.PS_MODELS:
        if verbose:
            print("Estimating propensity scores...")
        if seed_opt is not None:
            dist_opts.setdefault("seed", seed_opt)
        ps, model = DIST.estimate_ps(kind, link, rhs, data, treat,
                                     s_weights=sw if kind != "bart" else None,
                                     estimand=estimand, options=dict(dist_opts), verbose=verbose)
        ps = np.asarray(ps, float)
    elif kind == "user":
        ps = np.asarray(dval, float)
        if len(ps) != n:
            raise ValueError("`distance` must be the same length as the dataset if specified as a vector")
    elif kind == "matrix":
        dmat = np.asarray(dval, float)
        if dmat.shape == (n, n):
            dmat = dmat[np.ix_(treat == 1, treat == 0)]
        elif dmat.shape != ((treat == 1).sum(), (treat == 0).sum()):
            raise ValueError("when supplied as a matrix, `distance` must have dimensions NxN or N1xN0")

    # A vector of scores must be finite. In a distance matrix, infinity
    # can instead denote a forbidden edge, so leave matrix handling separate.
    if ps is not None and (ps.shape != (n,) or not np.isfinite(ps).all()):
        raise ValueError("`distance` must contain one finite score per row")
    # discard
    discarded = _discard(treat, ps, discard)
    if reestimate and discarded.any() and kind in DIST.PS_MODELS:
        keep = ~discarded
        ps2, model = DIST.estimate_ps(kind, link, rhs, data.loc[keep], treat[keep],
                                      s_weights=None if sw is None else sw[keep],
                                      estimand=estimand, options=dict(dist_opts))
        ps = ps.copy()
        if not np.isfinite(ps2).all():
            raise ValueError("reestimated `distance` scores must be finite")
        ps[keep] = ps2

    # Mahalanobis-type covariates (computed once; used by several methods)
    mahcovs = None
    if method in ("nearest", "optimal", "full", "quick", "cardinality") and \
            (is_full_mahalanobis or mahcovs_fr is not None):
        fr = covs if is_full_mahalanobis else mahcovs_fr
        if fr.shape[1] == 0:
            raise ValueError(f"covariates must be specified in the input formula when distance = '{metric}'")
        Xm = D.covs_matrix(fr, factor_scale=1 / np.sqrt(2)).values
        tr_ = metric if is_full_mahalanobis else "mahalanobis"
        if method == "cardinality":
            tr_ = "mahalanobis"
        mahcovs = DIST.transform_covariates(Xm, tr_, treat=treat, s_weights=sw, discarded=discarded)

    # caliper
    cal, calcovs = _process_caliper(caliper, method, data, covs, mahcovs_fr, ps, dmat,
                                    discarded, std_caliper)

    ctx = SimpleNamespace(
        treat=treat, n=n, data=data, rhs=rhs, covs=covs, cem_ranges=cem_ranges, distance=ps, distance_mat=dmat,
        is_full_mahalanobis=is_full_mahalanobis, metric=metric, mahcovs=mahcovs,
        mahcovs_frame=mahcovs_fr, discarded=discarded,
        exact=D.exact_codes(exactcovs) if exactcovs is not None else None,
        exactcovs=exactcovs,
        antiexact=None if antiexactcovs is None else np.column_stack(
            [pd.factorize(antiexactcovs[c])[0] for c in antiexactcovs.columns]).astype(np.int64),
        caliper=cal, caliper_covs=calcovs, s_weights=sw, estimand=estimand, ratio=ratio,
        min_controls=min_controls, max_controls=max_controls, reuse_max=reuse_max,
        replace=replace, m_order=m_order, unit_id=unit_id_codes, rng=rng, verbose=verbose,
        kwargs=kwargs, formula=formula, link=link, kind=kind)

    from . import _solverinfo
    _solverinfo.start()
    try:
        if method is None:
            out = dict(weights=(~discarded).astype(float))
        else:
            out = _dispatch(method)(ctx)
    finally:
        solver_info = _solverinfo.finish()
    weights = np.asarray(out["weights"], float)
    if normalize:
        weights = make_sum_to_n(weights, treat)

    # X: covariates + any extra variables used, without duplicates
    X = covs.copy(deep=False)
    for extra in (exactcovs, mahcovs_fr, calcovs, antiexactcovs):
        if extra is None:
            continue
        for c in extra.columns:
            if c not in X.columns:
                X[c] = extra[c].values

    res = MatchIt()
    res.method = method
    res.estimand = estimand
    res.formula = formula
    res.call = call
    res.data = data
    res.index = data.index
    res.treat = pd.Series(treat, index=data.index, name=lhs)
    res.treat_name = lhs
    res.weights = pd.Series(weights, index=data.index, name="weights")
    res.distance = None if ps is None else pd.Series(ps, index=data.index, name="distance")
    res.discarded = pd.Series(discarded, index=data.index, name="discarded")
    res.s_weights = None if sw is None else pd.Series(sw, index=data.index, name="s_weights")
    res.X = X
    res.model = model
    res.caliper = cal
    res.exact = exact
    res.mahvars = mahvars
    res.q_cut = out.get("q_cut")
    res.obj = out.get("obj") if include_obj else None
    sub = out.get("subclass")
    res.subclass = None if sub is None else _subclass_series(sub, data.index)
    mm = out.get("match_matrix")
    if mm is not None:
        res._mm = np.asarray(mm, np.int64)
        res._focal_idx = np.asarray(out["focal_idx"], np.int64)
    else:
        res._mm = None
        res._focal_idx = None
    res.solver_info = solver_info
    res.options = options_used
    res.info = dict(method=method, distance=kind if kind not in ("user", "matrix", "metric") else
                    ("user" if kind != "metric" else metric), link=link, discard=discard,
                    replace=replace, ratio=ratio, mahalanobis=is_full_mahalanobis or mahvars is not None,
                    metric=metric, distance_is_matrix=kind == "matrix", normalize=normalize,
                    reuse_max=reuse_max)
    return res


def _subclass_series(sub, index):
    sub = np.asarray(sub)
    vals = pd.array(np.where(sub >= 0, sub + 1, 0), dtype="Int64")
    vals[sub < 0] = pd.NA
    return pd.Series(pd.Categorical(vals), index=index, name="subclass")


def _dispatch(method):
    if method == "nearest":
        from ._nearest import matchit2nearest
        return matchit2nearest
    if method == "optimal":
        from ._optimal import matchit2optimal
        return matchit2optimal
    if method == "full":
        from ._optimal import matchit2full
        return matchit2full
    if method == "quick":
        from ._quick import matchit2quick
        return matchit2quick
    if method == "genetic":
        from ._genetic import matchit2genetic
        return matchit2genetic
    if method == "cem":
        from ._exactcem import matchit2cem
        return matchit2cem
    if method == "exact":
        from ._exactcem import matchit2exact
        return matchit2exact
    if method == "subclass":
        from ._subclass import matchit2subclass
        return matchit2subclass
    if method == "cardinality":
        from ._cardinality import matchit2cardinality
        return matchit2cardinality
    raise ValueError(method)


def _ignored_inputs(method, distance, mahvars, exact, antiexact, caliper, discard,
                    reestimate, replace, ratio, m_order, estimand):
    ign = set()
    if method is None:
        return {"exact", "mahvars", "antiexact", "caliper", "replace", "m_order", "ratio"}
    allowed = {
        "nearest": {"distance", "exact", "mahvars", "antiexact", "caliper", "discard", "replace", "m_order",
                    "ratio"},
        "optimal": {"distance", "exact", "mahvars", "antiexact", "discard", "ratio"},
        "full": {"distance", "exact", "mahvars", "antiexact", "caliper", "discard"},
        "quick": {"distance", "exact", "mahvars", "caliper", "discard"},
        "genetic": {"distance", "exact", "mahvars", "antiexact", "caliper", "discard", "replace", "m_order",
                    "ratio"},
        "cem": {"m_order"},
        "exact": set(),
        "subclass": {"distance", "discard"},
        "cardinality": {"exact", "mahvars", "discard", "ratio"},
    }[method]
    given = {"distance": True, "mahvars": mahvars is not None, "exact": exact is not None,
             "antiexact": antiexact is not None, "caliper": caliper is not None,
             "discard": not (isinstance(discard, str) and discard == "none"),
             "replace": bool(replace), "m_order": m_order is not None,
             "ratio": ratio is not None and ratio != 1}
    for k, g in given.items():
        if k not in allowed:
            ign.add(k)
            if g and k != "distance":
                warnings.warn(f"The argument `{k}` is not used with method = '{method}' and will be ignored",
                              UserWarning)
    return ign


def _process_ratio(ratio, method, min_controls, max_controls):
    if method in ("nearest", "optimal"):
        ratio = 1 if ratio is None else ratio
        if ratio < 1:
            raise ValueError("`ratio` must be >= 1")
        if max_controls is None:
            if ratio != round(ratio):
                raise ValueError("`ratio` must be a whole number when `max_controls` is not specified")
            ratio = int(round(ratio))
            min_controls = None
        else:
            max_controls = int(max_controls)
            if ratio == 1:
                raise ValueError("`ratio` must be greater than 1 for variable ratio matching")
            if max_controls <= ratio:
                raise ValueError("`max_controls` must be greater than `ratio` for variable ratio matching")
            min_controls = 1 if min_controls is None else int(min_controls)
            if min_controls < 1:
                raise ValueError("`min_controls` cannot be less than 1 for variable ratio matching")
            if min_controls >= ratio:
                raise ValueError("`min_controls` must be less than `ratio` for variable ratio matching")
    elif method == "full":
        max_controls = np.inf if max_controls is None else float(max_controls)
        min_controls = 0.0 if min_controls is None else float(min_controls)
        ratio = 1
    elif method == "genetic":
        ratio = 1 if ratio is None else int(ratio)
        min_controls = max_controls = None
    elif method == "cardinality":
        ratio = 1 if ratio is None else ratio
        min_controls = max_controls = None
    else:
        min_controls = max_controls = None
    return ratio, min_controls, max_controls


def _discard(treat, ps, option):
    n = len(treat)
    if option is None:
        return np.zeros(n, bool)
    if not isinstance(option, str):
        arr = np.asarray(option, bool)
        if arr.shape != (n,):
            raise ValueError("`discard` must be a string or a boolean array of length n")
        return arr
    option = option.lower()
    if option == "none":
        return np.zeros(n, bool)
    if ps is None:
        raise ValueError("`discard` must be a boolean array or 'none' in the absence of a propensity score")
    pmax0, pmax1 = ps[treat == 0].max(), ps[treat == 1].max()
    pmin0, pmin1 = ps[treat == 0].min(), ps[treat == 1].min()
    if option == "both":
        return (ps < max(pmin0, pmin1)) | (ps > min(pmax0, pmax1))
    if option == "control":
        return (ps < pmin1) | (ps > pmax1)
    if option in ("treated", "treat"):
        return (ps < pmin0) | (ps > pmax0)
    raise ValueError("`discard` must be 'none', 'both', 'control', 'treated' or a boolean array")


def _process_caliper(caliper, method, data, covs, mahcovs, ps, dmat, discarded, std_caliper):
    if caliper is None or method not in ("nearest", "genetic", "full", "quick"):
        return None, None
    if np.isscalar(caliper):
        caliper = {"": float(caliper)}
    caliper = {("" if k in (None, "distance") else k): float(v) for k, v in dict(caliper).items()}
    if not all(np.isfinite(v) for v in caliper.values()):
        raise ValueError("`caliper` widths must be finite. Use None for no restriction")
    if not caliper:
        return None, None
    if "" in caliper and ps is None and dmat is None:
        raise ValueError("all entries in `caliper` must be named when `distance` does not correspond "
                         "to a propensity score")
    if isinstance(std_caliper, bool):
        std = {k: std_caliper for k in caliper}
    else:
        std = {("" if k in (None, "distance") else k): bool(v) for k, v in dict(std_caliper).items()}
        for k in caliper:
            std.setdefault(k, True)

    def getvar(k):
        if k == "":
            return ps
        for src in (data, covs, mahcovs):
            if src is not None and k in src.columns:
                v = src[k]
                if isinstance(v.dtype, pd.CategoricalDtype) or D.is_text_dtype(v.dtype):
                    raise ValueError(f"Calipers cannot be used with factor or character variables: {k}")
                values = np.asarray(v, float)
                if not np.isfinite(values).all():
                    raise ValueError(f"`caliper` variable {k} must be finite")
                return values
        raise ValueError(f"All variables named in `caliper` must be in `data`: {k}")

    out = {}
    for k, v in caliper.items():
        if std.get(k, True):
            if k == "" and dmat is not None:
                raise ValueError("when `distance` is a matrix and a caliper for it is specified, "
                                 "`std_caliper` must be False for the distance")
            x = getvar(k)
            v = v * np.std(x[~discarded], ddof=1)
            if not np.isfinite(v):
                raise ValueError("standardized `caliper` width must be finite")
        out[k] = v
    if any(v < 0 for v in out.values()) and method not in ("nearest", "genetic", "full"):
        raise ValueError(f"calipers cannot be negative with method = '{method}'")
    named = [k for k in out if k != ""]
    calcovs = pd.DataFrame({k: getvar(k) for k in named}, index=data.index) if named else None
    return out, calcovs


# --------------------------------------------------------------------------- result object

class MatchIt:
    """Result of :func:`matchit`. Mirrors the components of R's `matchit` object."""

    @property
    def match_matrix(self):
        """Match matrix as a DataFrame: one row per focal unit, matched unit labels (NaN = none)."""
        if self._mm is None:
            if self.subclass is not None and self.method in ("optimal", "full", "quick", "cardinality",
                                                             "cem", "exact"):
                return None
            return None
        idx = self.index
        lab = np.asarray(idx, dtype=object)
        mm = self._mm
        vals = np.where(mm >= 0, lab[np.clip(mm, 0, None)], None)
        df = pd.DataFrame(vals, index=idx[self._focal_idx],
                          columns=[str(j + 1) for j in range(mm.shape[1])])
        return df

    @property
    def nn(self):
        from ._summary import sample_sizes
        return sample_sizes(self.treat.values, self.weights.values, self.discarded.values,
                            None if self.s_weights is None else self.s_weights.values)

    def summary(self, interactions=False, addlvariables=None, standardize=True, data=None,
                pair_dist=True, un=True, improvement=False, subclass=False):
        from ._summary import summary_matchit
        return summary_matchit(self, interactions=interactions, addlvariables=addlvariables,
                               standardize=standardize, data=data, pair_dist=pair_dist, un=un,
                               improvement=improvement, subclass=subclass)

    def plot(self, type="qq", which_xs=None, data=None, per_page=6, **kw):
        """Balance plots: 'qq', 'ecdf', 'density', 'jitter', 'histogram' or 'overlap'.

        Returns a matplotlib Figure (a list of Figures when covariates span several pages)."""
        from ._plot import plot_matchit
        return plot_matchit(self, type=type, which_xs=which_xs, data=data, per_page=per_page, **kw)

    def match_data(self, data=None, drop_unmatched=True, distance="distance", weights="weights",
                   subclass="subclass", include_s_weights=True):
        from ._matchdata import match_data
        return match_data(self, data=data, drop_unmatched=drop_unmatched, distance=distance,
                          weights=weights, subclass=subclass, include_s_weights=include_s_weights)

    def get_matches(self, distance="distance", weights="weights", subclass="subclass", id="id",
                    data=None, include_s_weights=True):
        from ._matchdata import get_matches
        return get_matches(self, distance=distance, weights=weights, subclass=subclass, id=id,
                           data=data, include_s_weights=include_s_weights)

    def estimate_effect(self, outcome, covariates=None, estimand=None, data=None, vcov="auto",
                        cluster=None, interaction=True, conf_level=0.95):
        """Treatment effect in the matched sample; see :func:`fastmatchit.estimate_effect`."""
        from ._effect import estimate_effect
        return estimate_effect(self, outcome, covariates=covariates, estimand=estimand, data=data,
                               vcov=vcov, cluster=cluster, interaction=interaction,
                               conf_level=conf_level)

    def __repr__(self):
        info = self.info
        lines = ["A `matchit` object"]
        lines.append(f" - method: {_method_text(self)}")
        if info["distance"] is not None or info["mahalanobis"]:
            dtxt = ""
            if info["metric"]:
                dtxt = info["metric"].replace("_", " ").title()
            elif info["mahalanobis"]:
                dtxt = "Mahalanobis"
            if info["distance"] is not None and info["distance"] not in DIST.MATCHIT_DISTANCES:
                if dtxt:
                    dtxt += " [matching]\n             "
                if info["distance_is_matrix"]:
                    dtxt += "User-defined (matrix)"
                elif info["distance"] == "user":
                    dtxt += "User-defined"
                else:
                    dtxt += "Propensity score"
                    tags = []
                    if self.caliper and "" in self.caliper:
                        tags.append("caliper")
                    if not (isinstance(info["discard"], str) and info["discard"] == "none"):
                        tags.append("common support")
                    if tags:
                        dtxt += f" [{', '.join(tags)}]"
                    dtxt += f"\n             - estimated with {_dist_text(info)}"
            lines.append(f" - distance: {dtxt}")
        if self.caliper:
            cs = ", ".join(f"{k if k else '<distance>'} ({round(v, 3)})" for k, v in self.caliper.items())
            lines.append(f" - caliper: {cs}")
        w = self.weights.values
        nm = "" if np.all(w == 1) else f", {int((w != 0).sum())} (matched)"
        lines.append(f" - number of obs.: {len(w)} (original){nm}")
        if self.s_weights is not None:
            lines.append(" - sampling weights: present")
        lines.append(f" - target estimand: {self.estimand}")
        if self.X is not None and self.X.shape[1]:
            cols = list(self.X.columns)
            lines.append(f" - covariates: {'too many to name' if len(cols) > 40 else ', '.join(cols)}")
        return "\n".join(lines)


def _method_text(m):
    info = m.info
    meth = info["method"]
    if meth is None:
        return "None (not matched)"
    if meth == "nearest":
        r = info["ratio"]
        s = f"{r}:1 nearest neighbor matching " + ("with replacement" if info["replace"] else "without replacement")
        return s
    return {"optimal": f"{info['ratio']}:1 optimal pair matching", "full": "Optimal full matching",
            "quick": "Generalized full matching", "genetic": f"{info['ratio']}:1 genetic matching",
            "cem": "Coarsened exact matching", "exact": "Exact matching",
            "cardinality": "Cardinality matching",
            "subclass": "Subclassification"}.get(meth, meth)


def _dist_text(info):
    d = info["distance"]
    link = info.get("link") or "logit"
    if d == "glm":
        return {"logit": "logistic regression", "probit": "probit regression",
                "cloglog": "complementary log-log regression", "log": "log-linear regression",
                "cauchit": "cauchit regression"}.get(link.replace("linear.", ""), "GLM") + \
            (" and linearized" if link.startswith("linear") else "")
    return {"gam": "generalized additive model", "gbm": "gradient boosting", "lasso": "lasso logistic regression",
            "ridge": "ridge logistic regression", "elasticnet": "elastic net logistic regression",
            "rpart": "CART", "randomforest": "random forest", "nnet": "neural network",
            "cbps": "covariate balancing propensity score (CBPS) estimation", "bart": "BART"}.get(d, d)
