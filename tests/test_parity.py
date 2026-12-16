"""Parity tests against R MatchIt 4.7.2 reference results (tests/fixtures/r_reference.json).

Run with:  pytest -q tests/test_parity.py
"""
import json
import pathlib
import warnings

import numpy as np
import pytest

import fastmatchit as fm

warnings.simplefilter("ignore")
REF = json.loads((pathlib.Path(__file__).parent / "fixtures" / "r_reference.json").read_text())
D = fm.load_lalonde()

KW = {
    "nearest": {}, "nearest_replace": dict(replace=True), "nearest_ratio2": dict(ratio=2),
    "nearest_caliper": dict(caliper=0.1),
    "nearest_calcov": dict(caliper={"": 0.25, "age": 5}, std_caliper={"": True, "age": False}),
    "nearest_exact": dict(exact=["race"]),
    "nearest_mahvars": dict(mahvars=["age", "educ", "re74"], caliper=0.2),
    "nearest_mahal": dict(distance="mahalanobis"), "nearest_robmahal": dict(distance="robust_mahalanobis"),
    "nearest_closest": dict(m_order="closest"), "nearest_atc": dict(estimand="ATC"),
    "nearest_discard": dict(discard="both"), "nearest_varratio": dict(ratio=2, max_controls=4),
    "nearest_probit": dict(link="probit"), "nearest_reuse2": dict(reuse_max=2),
    "exact": {}, "cem": {}, "cem_k2k": dict(k2k=True), "subclass": {},
    "subclass_ate": dict(estimand="ATE", subclass=10),
    "optimal": {}, "optimal_ratio2": dict(ratio=2), "full": {}, "full_maxc": dict(max_controls=3),
}
# nearest_probit is left out: its reference was built with R linked to OpenBLAS, whose rounding
# changes exact ties; it is checked in test_validation.py against CRAN R.
# Multivariate-distance configurations are also left out here: near-ties in the distances
# break differently across platforms; test_validation.py checks them for equivalence.
_PLATFORM = {"nearest_probit", "nearest_mahal", "nearest_robmahal", "nearest_mahvars", "cem_k2k"}
EXACT_PARITY = [k for k in KW if not k.startswith(("optimal", "full")) and k not in _PLATFORM]


def _fit(key):
    ref = REF[key]
    return fm.matchit(ref["formula"], data=D, method=ref["method"], **KW[key]), ref


@pytest.mark.parametrize("key", EXACT_PARITY)
def test_weights_and_balance_match_r(key):
    m, ref = _fit(key)
    np.testing.assert_allclose(m.weights.values, ref["weights"], atol=1e-8)
    s = m.summary().sum_matched.values
    r = np.array(ref["sum_matched"], float)
    r[r == -999] = np.nan
    np.testing.assert_allclose(s[:, :r.shape[1]], r, atol=1e-6, equal_nan=True)


def _cost(sub, x, t):
    tot = 0.0
    for s in np.unique(sub[sub >= 0]):
        mem = np.nonzero(sub == s)[0]
        a, b = mem[t[mem] == 1], mem[t[mem] == 0]
        tot += np.abs(x[a][:, None] - x[b][None, :]).sum()
    return tot


@pytest.mark.parametrize("key", [k for k in KW if k.startswith(("optimal", "full"))])
def test_optimal_full_at_least_as_good_as_r(key):
    """optmatch rounds distances (tol = 0.001); we solve exactly, so total within-subclass
    distance must be <= R's, with the same number of matched units."""
    m, ref = _fit(key)
    x, t = m.distance.values, D.treat.values
    sub = np.asarray(m.subclass.cat.codes)
    rsub = np.asarray(ref["subclass"], int) - 1
    rsub[rsub < 0] = -1
    assert _cost(sub, x, t) <= _cost(rsub, x, t) + 1e-9
    if key != "full_maxc":
        assert (sub >= 0).sum() == (rsub >= 0).sum()


def test_all_methods_run():
    f = "treat ~ age + educ + race + married + nodegree + re74 + re75"
    for meth in ["nearest", "optimal", "full", "quick", "genetic", "cem", "exact", "cardinality", "subclass", None]:
        kw = dict(pop_size=20, max_generations=5) if meth == "genetic" else {}
        m = fm.matchit(f, data=D, method=meth, random_state=1, **kw)
        assert (m.weights >= 0).all()
        m.summary()
    for dist in ["gam", "gbm", "lasso", "ridge", "elasticnet", "rpart", "randomforest", "cbps",
                 "scaled_euclidean", "euclidean", "linear.logit", "cloglog", "cauchit"]:
        fm.matchit(f, data=D, method="nearest", distance=dist, random_state=1)
    fm.matchit(f, data=D, method="nearest", distance="nnet", distance_options={"size": 3})


def test_match_data_and_get_matches():
    m = fm.matchit("treat ~ age + educ + race", data=D, method="nearest", ratio=2, replace=True)
    md = m.match_data()
    assert {"weights", "distance"} <= set(md.columns)
    gm = m.get_matches()
    assert len(gm) == (m._mm >= 0).sum() + (m._mm[:, 0] >= 0).sum()
