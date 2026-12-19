"""Propensity score GLM: accuracy under near collinearity, separation, rare levels and
sampling weights; in-memory and blocked paths agree; R's warnings are raised."""
import warnings

import numpy as np
import pandas as pd
import pytest

import fastmatchit as fm
from fastmatchit._glm import glm_binomial, glm_binomial_blocked

sm = pytest.importorskip("statsmodels.api")


class _Design:
    def __init__(self, X):
        self.X = X
        self.n, self.ncol = X.shape
        self.columns = [f"c{i}" for i in range(X.shape[1])]

    def block(self, a, b, buf):
        return self.X[a:b]


def _data(eps, n=4000, seed=0, weights=False):
    rng = np.random.default_rng(seed)
    x1 = rng.normal(size=n)
    x2 = x1 + eps * rng.normal(size=n)
    x3 = rng.normal(size=n)
    rare = (rng.random(n) < 0.004).astype(float)
    X = np.c_[np.ones(n), x1, x2, x3, rare]
    y = (rng.random(n) < 1 / (1 + np.exp(-(0.5 * x1 + x3 + 0.7 * rare)))).astype(float)
    w = rng.uniform(0.2, 3, n) if weights else None
    return X, y, w


@pytest.mark.parametrize("eps", [1.0, 1e-3, 1e-6, 1e-8])
@pytest.mark.parametrize("weights", [False, True])
def test_scores_match_statsmodels(eps, weights):
    X, y, w = _data(eps, weights=weights)
    r = glm_binomial(X.copy(), y, weights=w)
    s = sm.GLM(y, X, family=sm.families.Binomial(), freq_weights=w).fit()
    tol = 1e-8 if eps >= 1e-6 else 1e-6
    assert np.abs(s.fittedvalues - r.fitted_values).max() < tol
    rb = glm_binomial_blocked(_Design(X), y, weights=w, block=700)
    assert np.abs(rb.fitted_values - r.fitted_values).max() < tol
    assert r.ill_conditioned == (eps <= 1e-6)


def test_separation_and_rank_warnings():
    rng = np.random.default_rng(3)
    n = 300
    d = pd.DataFrame(dict(x=rng.normal(size=n)))
    d["t"] = (d.x > 0.5).astype(int)            # complete separation
    with pytest.warns(RuntimeWarning, match="numerically 0 or 1"):
        fm.matchit("t ~ x", data=d)
    d["t"] = (rng.random(n) < 0.3).astype(int)
    d["x2"] = 2 * d.x + 1                         # exact collinearity
    with pytest.warns(RuntimeWarning, match="ill conditioned or rank deficient"):
        fm.matchit("t ~ x + x2", data=d)
