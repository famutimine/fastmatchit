"""Scaling across data regimes (fastmatchit only).

    python regimes.py OUTPUT_DIR [--sizes 100000 1000000] [--threads 1]

Each regime changes one feature of the main simulation: the seed, the treated share,
overlap, ties in the score, a many-level factor, the number of Mahalanobis covariates or
the supply of controls. For every regime, size and method one fresh process records the
first and a second (steady-state) call, the solver status and certificate rounds, the size
of the candidate graph per unit and the increase in resident memory during the call.
"""
from __future__ import annotations

import argparse
import json
import os
import pathlib
import subprocess
import sys
import time

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).parent.resolve()

REGIMES = {
    "baseline_seed1": dict(seed=1),
    "baseline_seed2": dict(seed=2),
    "baseline_seed3": dict(seed=3),
    "treated_10pct": dict(intercept=-2.6),
    "treated_50pct": dict(intercept=0.0),
    "poor_overlap": dict(slope=3.0),
    "tied_scores": dict(discrete=True),
    "factor_500": dict(levels=500),
    "mahal_20_covariates": dict(p=20),
    "scarce_controls": dict(intercept=-0.25, slope=2.0),
}
METHODS = {
    "nearest": dict(method="nearest"),
    "nearest_mahal": dict(method="nearest", distance="mahalanobis"),
    "nearest_exact_factor": dict(method="nearest", exact=["f"]),
    "optimal": dict(method="optimal"),
    "full": dict(method="full"),
    "full_caliper": dict(method="full", caliper=0.05),
    "quick": dict(method="quick"),
    "cem": dict(method="cem", cutpoints=4),
}


def simulate(n, seed=2026, p=6, intercept=-1.3, slope=1.0, discrete=False, levels=4):
    rng = np.random.default_rng(seed)
    if discrete:
        X = rng.binomial(1, 0.5, size=(n, p)).astype(float)    # 64 covariate patterns; with the
        # 4-level factor in the formula the fitted score takes 256 distinct values
    else:
        X = rng.normal(size=(n, p))
    f = rng.integers(0, levels, n)
    beta = slope * np.linspace(0.6, -0.3, p)
    lin = intercept + X @ beta + np.where(f % 4 == 0, .3, -.2)
    t = rng.binomial(1, 1 / (1 + np.exp(-lin)))
    d = pd.DataFrame(X, columns=[f"x{i + 1}" for i in range(p)])
    d["f"] = pd.Categorical(f)
    d["treat"] = t
    return d


def worker(regime, n, key, out):
    import fastmatchit as fm
    import psutil
    import warnings
    warnings.simplefilter("ignore")
    cfg = REGIMES[regime]
    d = simulate(n, **{k: v for k, v in cfg.items()})
    covs = [c for c in d.columns if c.startswith("x")]
    formula = "treat ~ " + " + ".join(covs + (["f"] if cfg.get("levels", 4) <= 4 else []))
    kw = dict(METHODS[key])
    proc = psutil.Process()
    res = dict(regime=regime, n=n, method=key, treated=int(d.treat.sum()))
    for label in ("first", "steady"):
        base = proc.memory_info().rss
        peak = [base]
        stop = [False]

        def poll():
            while not stop[0]:
                peak[0] = max(peak[0], proc.memory_info().rss)
                time.sleep(0.02)
        import threading
        th = threading.Thread(target=poll, daemon=True)
        th.start()
        c0, t0 = time.process_time(), time.perf_counter()
        m = fm.matchit(formula, data=d, **kw)
        res[f"{label}_seconds"] = time.perf_counter() - t0
        res[f"{label}_cpu"] = time.process_time() - c0
        stop[0] = True
        th.join()
        res[f"{label}_incremental_gib"] = (peak[0] - base) / 2 ** 30
    w, t = m.weights.to_numpy(), m.treat.to_numpy()
    res.update(matched_treated=int(((w > 0) & (t == 1)).sum()),
               matched_control=int(((w > 0) & (t == 0)).sum()),
               process_peak_gib=getattr(proc.memory_info(), "peak_wset", proc.memory_info().rss) / 2 ** 30)
    info = m.solver_info or []
    if info:
        res["status"] = ";".join(sorted({str(r.get("status")) for r in info}))
        res["rounds_max"] = max(int(r.get("rounds") or 0) for r in info)
        e = sum(int(r.get("graph_edges") or 0) for r in info)
        res["graph_edges_per_unit"] = e / n
        res["subproblems"] = len(info)
    pathlib.Path(out).write_text(json.dumps(res))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--sizes", type=int, nargs="+", default=[100000, 1000000])
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--timeout", type=int, default=1800)
    ap.add_argument("--worker", nargs=4, default=None)
    a = ap.parse_args()
    if a.worker:
        worker(a.worker[0], int(a.worker[1]), a.worker[2], a.worker[3])
        return
    out = pathlib.Path(a.out)
    (out / "raw").mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    for v in ("FASTMATCHIT_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
              "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        env[v] = str(a.threads)
    rows = []
    for n in a.sizes:
        for regime in REGIMES:
            for key in METHODS:
                # Mahalanobis matching on one thread takes minutes per call at 1,000,000 units
                # (Table 4); the regimes study keeps it to 100,000 units
                if key == "nearest_mahal" and n > 100_000:
                    continue
                f = out / "raw" / f"{regime}_{key}_{n}.json"
                t0 = time.time()
                try:
                    p = subprocess.run([sys.executable, __file__, str(out), "--worker", regime, str(n),
                                        key, str(f)], env=env, capture_output=True, text=True,
                                       timeout=a.timeout)
                    if p.returncode == 0:
                        r = json.loads(f.read_text())
                        r["status_run"] = "ok"
                    else:
                        r = dict(regime=regime, n=n, method=key,
                                 status_run="error " + (p.stderr.strip().splitlines() or ["?"])[-1][:200])
                except subprocess.TimeoutExpired:
                    r = dict(regime=regime, n=n, method=key, status_run=f"timeout {a.timeout} s")
                r["process_seconds"] = time.time() - t0
                rows.append(r)
                print(r.get("regime"), n, key, r.get("status_run"), r.get("steady_seconds"), flush=True)
                pd.DataFrame(rows).to_csv(out / "regimes.csv", index=False)


if __name__ == "__main__":
    main()
