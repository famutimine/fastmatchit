"""Replay against independent R choices and guard against false tie classifications."""
from pathlib import Path
import sys

import numpy as np
import pytest

import fastmatchit as fm
from fastmatchit._glm import glm_binomial, glm_binomial_blocked

sys.path.insert(0, str(Path(__file__).parent / "validation"))
import ledger
import replay


def test_cauchit_crossed_scores():
    d = ledger.data("ggi")
    f = ledger.DATASETS["ggi"]["formula"]
    with pytest.warns(RuntimeWarning, match="separation"):
        m = fm.matchit(f, data=d, link="cauchit")
    with np.load(replay.WITNESS) as z:
        assert m.model.converged and m.model.separating_indicator and z["fit"][1] == 1
        assert m.model.iter == z["fit"][0]
        np.testing.assert_allclose(m.model.deviance, z["fit"][2], atol=1e-7, rtol=0)
        np.testing.assert_allclose(m.distance, z["cauchit"], atol=1e-8, rtol=0)
        ref = ledger.load_reference()["ggi"]["nearest_cauchit"]
        for x in (z["cauchit"], z["python"]):
            cross = fm.matchit(f, data=d, distance=x, m_order="largest")
            assert ledger._py_pairs(cross) == ledger._r_pairs(ref)
            np.testing.assert_array_equal(cross._mm[:, 0], z["cross"])
            np.testing.assert_allclose(cross.weights, ref["weights"], rtol=0, atol=1e-10)


@pytest.mark.parametrize("arm", [0, 1, None])
def test_cauchit_blocked_and_dense(arm):
    rng = np.random.default_rng(111)
    x = rng.normal(size=1600)
    indicator = (np.arange(len(x)) % 8 == 0).astype(float)
    X = np.column_stack([np.ones(len(x)), x, indicator])
    t = (rng.uniform(size=len(x)) < .5 + np.arctan(x)/np.pi).astype(float)
    if arm is not None:
        t[indicator == 1] = arm
    w = rng.uniform(.5, 2, size=len(x))

    class Design:
        n, ncol = X.shape
        columns = ["one", "x", "indicator"]

        def block(self, start, stop, buf):
            return X[start:stop]

    a = glm_binomial(X, t, w, link="cauchit", maxit=60)
    b = glm_binomial_blocked(Design(), t, w, link="cauchit", maxit=60, block=173)
    assert a.converged and b.converged
    assert a.separating_indicator == b.separating_indicator == (arm is not None)
    np.testing.assert_allclose(a.fitted_values, b.fitted_values, atol=1e-8, rtol=0)


def test_replay_rejects_nonminimum():
    with pytest.raises(AssertionError):
        replay.graph(np.array([0., 1., 3., 4.]), np.array([0, 1, 0, 1]),
                     np.array([3, 0, 3, 2]))


def test_genuinely_different_assignment_rejected():
    d = ledger.data("ggi")
    t = np.asarray(d.phn_c1)
    pairs = ledger._r_pairs(ledger.load_reference()["ggi"]["cem_k2k"])
    invalid = dict(pairs)
    first = next(i for i in pairs if pairs[i])
    invalid[first] = [first]
    with pytest.raises(ValueError, match="invalid control"):
        replay.verify_cem(d, t, invalid, pairs)

