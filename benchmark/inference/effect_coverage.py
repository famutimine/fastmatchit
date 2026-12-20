"""Conditional coverage of effect intervals after matching (fixed matched design).

For each design the matched set, weights and subclasses are held fixed and outcomes are
redrawn from a model that the fully interacted regression contains:
    y = 2 * treat + g(x) + e,
so the conditional ATT (or ATE) equals 2 in every draw. For every draw the estimate and the
standard errors of estimate_effect() are computed in vectorized form; one draw per design is
checked against the public function. Two intervals are compared:
    "HC1, normal"  cluster-robust HC1 (sandwich::vcovCL default) with a normal quantile
    "CR2, t"       bias-reduced CR2 with Satterthwaite degrees of freedom (clubSandwich)
The four "support" designs hold 40 pairs fixed (distance zero) with 20 treated and k
controls at x = 1 (k = 1, 2, 10, 20) and y = 2 * treat + e, e standard normal; they test
limited support with a correctly specified mean. With k = 1 the regression fits the single
control exactly and CR2 misses most of the variance; the public function then withholds
inference, which the "public_inference" column records. The support designs use 50,000
draws and a common seed (11617), as in the referee's experiment.
Each row records the design, estimand, noise model, seed, the exact SD of the estimate, the
mean and root mean squared standard errors, the expected CR2 variance under the working
model (exact variance times one minus the unestimated share), the df, the coverage counts
and exact binomial 95% intervals for Monte Carlo error.
Usage: python effect_coverage.py OUTDIR [--reps 10000] [--seed 9812]
"""
import argparse
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import fastmatchit as fm
from fastmatchit import _design as D
from fastmatchit._effect import _cr2, _keep_columns

warnings.simplefilter("ignore")


def lalonde():
    d = fm.load_lalonde()
    return d, "treat ~ age + educ + race + married + nodegree + re74 + re75"


def overlap_sim(n=2000, seed=11, slope=1.5):
    rng = np.random.default_rng(seed)
    X = rng.standard_normal((n, 4))
    lp = -1.0 + slope * X[:, 0] + 0.5 * slope * X[:, 1]
    t = rng.random(n) < 1 / (1 + np.exp(-lp))
    d = pd.DataFrame(X, columns=["x1", "x2", "x3", "x4"])
    d["treat"] = t.astype(int)
    return d, "treat ~ x1 + x2 + x3 + x4"


def design(name):
    """(label, MatchIt result, data, formula, mean function g, error sd function)."""
    d, f = lalonde() if not name.startswith("sim") else overlap_sim()
    zage = None
    if "x1" in d:
        g = lambda md: md["x1"].to_numpy(float)
    else:
        mu, sd = d["age"].mean(), d["age"].std()
        g = lambda md: ((md["age"] - mu) / sd).to_numpy(float)
    hom = lambda md: np.ones(len(md))
    if "x1" in d:
        het = lambda md: np.exp(0.5 * md["x1"].to_numpy(float))
    else:
        het = lambda md: np.exp(0.5 * ((md["age"] - d["age"].mean()) / d["age"].std()).to_numpy(float)) \
            * np.where(md["treat"] == 1, 1.5, 1.0)
    if name == "lalonde_full":
        m = fm.matchit(f, data=d, method="full")
        return "LaLonde, full matching", m, hom
    if name == "lalonde_full_het":
        m = fm.matchit(f, data=d, method="full")
        return "LaLonde, full matching, heteroskedastic errors", m, het
    if name == "lalonde_nearest":
        m = fm.matchit(f, data=d, method="nearest")
        return "LaLonde, 1:1 nearest neighbor", m, hom
    if name == "lalonde_full_ate":
        m = fm.matchit(f, data=d, method="full", estimand="ATE")
        return "LaLonde, full matching, ATE", m, hom
    if name == "sim_full":
        m = fm.matchit(f, data=d, method="full")
        return "Simulated poor overlap, full matching", m, hom
    if name == "sim_full_het":
        m = fm.matchit(f, data=d, method="full")
        return "Simulated poor overlap, full matching, heteroskedastic", m, het
    raise ValueError(name)


def support_design(k):
    t = np.repeat([1, 0], 40)
    x = np.r_[np.arange(40) < 20, np.arange(40) < k].astype(int)
    d = pd.DataFrame(dict(treat=t, x=x))
    m = fm.matchit("treat ~ x", data=d, distance=np.zeros(80))
    return (f"40 pairs, {k} control{'s' if k > 1 else ''} with x = 1", m,
            lambda md: np.ones(len(md)))


DESIGNS = ["lalonde_full", "lalonde_full_het", "lalonde_full_ate", "lalonde_nearest",
           "sim_full", "sim_full_het", "support_1", "support_2", "support_10", "support_20"]
NOISE = {"lalonde_full_het": "normal, sd exp(0.5 z_age) x (1.5 if treated)",
         "sim_full_het": "normal, sd exp(0.5 x1)"}
SUPPORT_REPS, SUPPORT_SEED = 50000, 11617


def pieces(m):
    """Design matrix, weights, clusters and contrast exactly as estimate_effect() builds them."""
    md = m.match_data()
    _, rhs = D.split_formula(m.formula)
    Xc = D.model_matrix(rhs, md, full_rank=True, intercept=False).to_numpy(float)
    a = md[m.treat_name].to_numpy(float)
    w = md["weights"].to_numpy(float)
    X = np.column_stack([np.ones(len(md)), a, Xc, Xc * a[:, None]])
    target = {"ATT": a == 1, "ATC": a == 0, "ATE": np.ones(len(a), bool)}[m.estimand]
    wt = w[target] / w[target].sum()
    c = np.zeros(X.shape[1])
    c[1] = 1.0
    c[2 + Xc.shape[1]:] = wt @ Xc[target]
    keep = _keep_columns(X * np.sqrt(w)[:, None])      # drop aliased columns as lm() does
    X, c = X[:, keep], c[keep]
    codes, uniq = pd.factorize(md["subclass"], sort=False)
    return md, X, w, np.asarray(codes), len(uniq), c


def run(name, reps, seed):
    if name.startswith("support_"):
        label, m, sdf = support_design(int(name.split("_")[1]))
        reps, seed = SUPPORT_REPS, SUPPORT_SEED
    else:
        label, m, sdf = design(name)
    md, X, w, codes, G, c = pieces(m)
    n, k = X.shape
    # mean function: standardized age (LaLonde), x1 (simulation) or none (support designs)
    if name.startswith("support_"):
        gx = np.zeros(n)
    elif "age" in md:
        d0 = fm.load_lalonde()
        gx = ((md["age"] - d0["age"].mean()) / d0["age"].std()).to_numpy(float)
    else:
        gx = md["x1"].to_numpy(float)
    a = X[:, 1]
    mean = 2 * a + gx
    sd = sdf(md)
    rng = np.random.default_rng(seed)
    Y = mean[:, None] + sd[:, None] * rng.standard_normal((n, reps))
    B = np.linalg.inv((X * w[:, None]).T @ X)
    h = (X * w[:, None]) @ (B @ c)                 # estimate = h' y
    est = h @ Y
    P = X @ (B @ (X * w[:, None]).T)              # hat matrix (weighted)
    E = Y - P @ Y
    # HC1 cluster (sandwich::vcovCL): c'Vc = adj * sum_g (sum_i a_i w_i e_i)^2
    av = X @ (B @ c)
    U = (w * av)[:, None] * E
    S = np.zeros((G, reps))
    np.add.at(S, codes, U)
    var_hc1 = G / (G - 1) * (n - 1) / (n - k) * (S ** 2).sum(0)
    # CR2: c'V c = sum_g (p_g' e_g)^2 with p_g = A_g W_g X_g M c; df from _cr2()
    _, df, cdiag, pfull = _cr2(X, w, E[:, 0], codes, G, c, return_p=True)
    Uq = pfull[:, None] * E
    S2 = np.zeros((G, reps))
    np.add.at(S2, codes, Uq)
    var_cr2 = (S2 ** 2).sum(0)
    # check draw 0 against the public function
    md2 = md.copy()
    md2["yy"] = Y[:, 0]
    r1 = fm.estimate_effect(m, "yy", data=md2, vcov="cluster")
    r2 = fm.estimate_effect(m, "yy", data=md2, vcov="CR2")
    public = "available" if np.isfinite(r2.std_error) else "withheld"
    chk = max(abs(r1.estimate - est[0]), abs(r1.std_error - np.sqrt(var_hc1[0])) / r1.std_error,
              abs(r2.estimate - est[0]),
              abs(r2.std_error - np.sqrt(var_cr2[0])) / r2.std_error if public == "available"
              else 0.0, abs(r2.df - df) / df)
    assert chk < 1e-8, (name, chk)
    exact_sd = float(np.sqrt((h ** 2 * sd ** 2).sum()))
    z = stats.norm.ppf(0.975)
    tq = stats.t.ppf(0.975, df)
    cov1 = np.abs(est - 2) <= z * np.sqrt(var_hc1)
    cov2 = np.abs(est - 2) <= tq * np.sqrt(var_cr2)
    wts = w / w.sum()
    csum = np.bincount(codes, weights=w, minlength=G) / w.sum()

    def ci(x):
        lo, hi = stats.beta.ppf([0.025, 0.975], [x + 0.0, x + 1.0], [reps - x + 1.0, reps - x + 0.0])
        return float(np.nan_to_num(lo, nan=0.0)), float(np.nan_to_num(hi, nan=1.0))
    lost = cdiag["cr2_lost_variance_share"]
    out = dict(design=label, key=name, n=n, clusters=G, k=k, estimand=m.estimand,
               noise=NOISE.get(name, "normal, sd 1"), response_model="correctly specified",
               largest_cluster_weight_share=float(csum.max()),
               ess=float(1 / (wts ** 2).sum()), reps=reps, seed=seed,
               true_effect=2.0, mean_estimate=float(est.mean()), exact_sd=exact_sd,
               empirical_sd=float(est.std(ddof=1)),
               hc1_mean_se=float(np.sqrt(var_hc1).mean()),
               hc1_rms_se=float(np.sqrt(var_hc1.mean())),
               cr2_mean_se=float(np.sqrt(var_cr2).mean()),
               cr2_rms_se=float(np.sqrt(var_cr2.mean())),
               cr2_expected_se=float(exact_sd * np.sqrt(1 - lost)) if not NOISE.get(name)
               else np.nan,
               cr2_lost_share=float(lost), cr2_df=float(df), public_inference=public,
               hc1_covered=int(cov1.sum()), cr2_covered=int(cov2.sum()),
               hc1_coverage=float(cov1.mean()), cr2_coverage=float(cov2.mean()),
               hc1_ci=ci(int(cov1.sum())), cr2_ci=ci(int(cov2.sum())), api_check=float(chk))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--reps", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=9812)
    ap.add_argument("--designs", nargs="*", default=DESIGNS)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for i, name in enumerate(a.designs):
        t0 = time.time()
        r = run(name, a.reps, a.seed + i)
        r["seconds"] = round(time.time() - t0, 2)
        rows.append(r)
        print(json.dumps(r), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(out / "coverage.csv", index=False)
    env = dict(python=sys.version.split()[0], numpy=np.__version__, fastmatchit=fm.__version__)
    (out / "environment.json").write_text(json.dumps(env, indent=1))


if __name__ == "__main__":
    main()
