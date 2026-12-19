"""Greedy nearest-neighbor matching: one total order for ties on every search path.

The multivariate scan (default below 2e8 focal-control pairs) and the KD-tree path (above)
must return the same ordered pairs. Both are compared with a brute-force greedy reference
that applies the documented order: smallest distance, then the largest gap in R's scan
positions, then the right-hand side.
"""
import warnings

import numpy as np
import pandas as pd
import pytest

import fastmatchit as fm
from fastmatchit import _nearest

warnings.filterwarnings("ignore", category=UserWarning)


def _mm(d, formula, **kw):
    m = fm.matchit(formula, data=d, distance="euclidean", **kw)
    return np.asarray(m.match_matrix.fillna(-1).astype(str).values)


def _both_paths(d, formula, monkeypatch, **kw):
    a = _mm(d, formula, **kw)
    monkeypatch.setattr(_nearest, "KD_THRESHOLD", 0)
    b = _mm(d, formula, **kw)
    monkeypatch.setattr(_nearest, "KD_THRESHOLD", 2e8)
    return a, b


def test_referee_example_same_on_both_paths(monkeypatch):
    n = 90
    t = np.zeros(n, int)
    t[:5] = 1
    d = pd.DataFrame(dict(t=t, x=np.tile([0, 1, 2], 30), z=np.tile([1, 1, 0, 0, 0, 1], 15)))
    a, b = _both_paths(d, "t ~ x + z", monkeypatch)
    assert (a == b).all()


@pytest.mark.parametrize("seed", range(8))
@pytest.mark.parametrize("ratio", [1, 2])
def test_tied_coordinates_same_on_both_paths(seed, ratio, monkeypatch):
    rng = np.random.default_rng(seed)
    n = int(rng.integers(60, 400))
    t = (rng.random(n) < 0.25).astype(int)
    d = pd.DataFrame(dict(t=t, x=rng.integers(0, 4, n), z=rng.integers(0, 3, n),
                          w=rng.integers(0, 2, n), g=rng.integers(0, 2, n)))
    a, b = _both_paths(d, "t ~ x + z + w", monkeypatch, ratio=ratio)
    assert (a == b).all()
    a, b = _both_paths(d, "t ~ x + z + w", monkeypatch, ratio=ratio, exact=["g"])
    assert (a == b).all()
    a, b = _both_paths(d, "t ~ x + z", monkeypatch, ratio=ratio, antiexact=["w"])
    assert (a == b).all()


def _brute_greedy(Z, t, gpos, ratio=1):
    """Exhaustive greedy reference (data order, rounds of one control each)."""
    focal = np.nonzero(t == 1)[0]
    avail = set(np.nonzero(t == 0)[0])
    out = {i: [] for i in focal}
    for _ in range(ratio):
        for i in focal:
            best, key = None, None
            for c in avail:
                d = np.sqrt(sum((Z[i, j] - Z[c, j]) ** 2 for j in range(Z.shape[1])))
                g = gpos[c] - gpos[i]
                k = (d, -abs(g), -int(g > 0))
                if key is None or k < key:
                    best, key = c, k
            if best is not None:
                out[i].append(best)
                avail.discard(best)
    return out


@pytest.mark.parametrize("seed", range(5))
def test_both_paths_match_exhaustive_greedy(seed, monkeypatch):
    rng = np.random.default_rng(100 + seed)
    n = 80
    t = (rng.random(n) < 0.3).astype(int)
    X = np.c_[rng.integers(0, 3, n), rng.integers(0, 2, n)].astype(float)
    d = pd.DataFrame(dict(t=t, x=X[:, 0], z=X[:, 1]))
    # R's scan positions: all units sorted by the first matching column, then row
    go = np.lexsort((X[:, 0], np.zeros(n)))
    gpos = np.empty(n, int)
    gpos[go] = np.arange(n)
    ref = _brute_greedy(X, t, gpos)
    for thr in (2e8, 0):
        monkeypatch.setattr(_nearest, "KD_THRESHOLD", thr)
        m = fm.matchit("t ~ x + z", data=d, distance="euclidean", m_order="data")
        got = {int(i): [int(v)] for i, v in zip(m.match_matrix.index, m.match_matrix.iloc[:, 0])}
        assert got == {int(k): [int(c) for c in v] for k, v in ref.items()}
