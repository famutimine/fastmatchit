"""Large simulated data for the fastmatchit-only scale test.

Exactly n_treated treated and n_control control units, 20 covariates:
x1..x16 continuous, b1 and b2 binary, cat1 (4 levels) and cat2 (3 levels).
Treated covariates are shifted, so the true propensity score is logistic in the covariates.
The data are generated in memory from a fixed seed (no CSV), in blocks, so every run
reproduces the same values; a SHA-256 checksum of the arrays is recorded for verification.
"""
import hashlib

import numpy as np
import pandas as pd

P_CONT = 16
SHIFT = np.linspace(0.35, -0.15, P_CONT)
LEVELS1, LEVELS2 = np.array(["a", "b", "c", "d"]), np.array(["u", "v", "w"])


def _group(rng, n, treated):
    s = SHIFT if treated else np.zeros(P_CONT)
    X = rng.standard_normal((n, P_CONT)) + s
    b1 = rng.binomial(1, 0.45 if treated else 0.35, n).astype(np.int8)
    b2 = rng.binomial(1, 0.30 if treated else 0.40, n).astype(np.int8)
    c1 = rng.choice(4, n, p=[.45, .30, .15, .10] if treated else [.35, .30, .20, .15]).astype(np.int8)
    c2 = rng.choice(3, n, p=[.40, .35, .25] if treated else [.34, .33, .33]).astype(np.int8)
    return X, b1, b2, c1, c2


def simulate_big(n_treated=2_000_000, n_control=20_000_000, seed=2026, block=1_000_000):
    rng = np.random.default_rng(seed)
    n = n_treated + n_control
    X = np.empty((n, P_CONT))
    b1 = np.empty(n, np.int8); b2 = np.empty(n, np.int8)
    c1 = np.empty(n, np.int8); c2 = np.empty(n, np.int8)
    treat = np.zeros(n, np.int8)
    pos = 0
    for grp, size in ((1, n_treated), (0, n_control)):
        left = size
        while left:
            k = min(block, left)
            Xb, b1b, b2b, c1b, c2b = _group(rng, k, grp == 1)
            sl = slice(pos, pos + k)
            X[sl], b1[sl], b2[sl], c1[sl], c2[sl] = Xb, b1b, b2b, c1b, c2b
            treat[sl] = grp
            pos += k
            left -= k
    # outcome with a true treatment effect of 2
    y = 1 + X[:, 0] - 0.5 * X[:, 1] + 2.0 * treat + rng.standard_normal(n)
    df = pd.DataFrame(X, columns=[f"x{i + 1}" for i in range(P_CONT)], copy=False)
    df["b1"] = b1
    df["b2"] = b2
    df["cat1"] = pd.Categorical.from_codes(c1, LEVELS1)
    df["cat2"] = pd.Categorical.from_codes(c2, LEVELS2)
    df["treat"] = treat
    df["y"] = y
    return df


def checksum(df):
    h = hashlib.sha256()
    for c in df.columns:
        v = df[c].cat.codes.to_numpy() if isinstance(df[c].dtype, pd.CategoricalDtype) else df[c].to_numpy()
        h.update(np.ascontiguousarray(v).tobytes())
    return h.hexdigest()


FORMULA = ("treat ~ " + " + ".join(f"x{i + 1}" for i in range(P_CONT)) + " + b1 + b2 + cat1 + cat2")
