import numpy as np, pandas as pd
def simulate(n, seed=0, p_cont=6):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, p_cont))
    cat = rng.choice(["a", "b", "c", "d"], size=n, p=[.4, .3, .2, .1])
    b1 = rng.binomial(1, 0.4, n)
    lin = -1.3 + X @ np.linspace(0.6, -0.3, p_cont) + 0.5 * b1 + np.where(cat == "a", .3, -.2)
    t = rng.binomial(1, 1 / (1 + np.exp(-lin)))
    df = pd.DataFrame(X, columns=[f"x{i+1}" for i in range(p_cont)])
    df["b1"] = b1; df["cat"] = pd.Categorical(cat); df["treat"] = t
    df["y"] = 1 + X[:, 0] + 2 * t + rng.normal(size=n)
    return df
