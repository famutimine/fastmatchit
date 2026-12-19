"""Generate identical simulated datasets for the R vs Python benchmark (CSV files)."""
import sys
import pathlib
import numpy as np
import pandas as pd


def simulate(n, seed=2026, p=6):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, p))
    cat = rng.choice(["a", "b", "c", "d"], size=n, p=[.4, .3, .2, .1])
    b1 = rng.binomial(1, 0.4, n)
    lin = -1.3 + X @ np.linspace(0.6, -0.3, p) + 0.5 * b1 + np.where(cat == "a", .3, -.2)
    t = rng.binomial(1, 1 / (1 + np.exp(-lin)))
    df = pd.DataFrame(X, columns=[f"x{i + 1}" for i in range(p)])
    df["b1"] = b1
    df["cat"] = cat
    df["treat"] = t
    df["y"] = 1 + X[:, 0] + 2 * t + rng.normal(size=n)
    # 200 blocks (not in the formula): exact matching on blk gives R's optmatch feasible
    # subproblems of about n/200 units, for the restricted-design comparison
    df["blk"] = rng.integers(1, 201, n)
    return df


if __name__ == "__main__":
    out = pathlib.Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    for n in [int(v) for v in sys.argv[2:]]:
        f = out / f"sim_{n}.csv"
        if not f.exists() or "blk" not in pd.read_csv(f, nrows=1).columns:
            simulate(n).to_csv(f, index=False, lineterminator="\n")
            print("wrote", f)
