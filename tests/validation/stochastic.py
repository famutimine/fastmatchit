"""Genetic and cardinality matching: distributions over seeds, compared with R MatchIt.

Genetic matching is stochastic, and cardinality matching is a time-limited mixed integer
program, so neither is compared unit by unit. For each dataset this script records, per seed
(genetic) or per tolerance (cardinality): matched counts by group, effective sample size of
the controls, the largest and mean absolute standardized mean difference over the covariates
(rows selected by name, so the score row is never counted and no covariate is dropped), the
largest eCDF difference, and for cardinality the solver status and optimality gap (Python
only: MatchIt does not return them).

    python tests/validation/stochastic.py OUTPUT_DIR [path/to/Rscript]

Writes stochastic_python.csv and, when R is available, stochastic_r.csv.
"""
from __future__ import annotations

import json
import pathlib
import subprocess
import sys
import tempfile
import time
import warnings

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE))
from grid import DATASETS  # noqa: E402
from ledger import data  # noqa: E402

SETS = ["lalonde", "lalonde_dw", "nuclearplants"]
SEEDS = list(range(1, 31))
POP = 100
TOLS = [0.1, 0.05, 0.01]
TIME = 60


def _ess(w):
    w = w[w > 0]
    return float(w.sum() ** 2 / (w ** 2).sum()) if len(w) else 0.0


def _row(ds, method, setting, m, secs, info=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = m.summary().sum_matched
    covs = s.loc[[i for i in s.index if i != "distance"]]      # by name: no score row here
    smd = np.abs(covs["Std. Mean Diff."].to_numpy(float))
    ecdf = covs["eCDF Max"].to_numpy(float) if "eCDF Max" in covs else np.array([np.nan])
    t = m.treat.to_numpy()
    w = m.weights.to_numpy()
    r = dict(dataset=ds, method=method, setting=setting, seconds=secs,
             matched_treated=int(((w > 0) & (t == 1)).sum()),
             matched_control=int(((w > 0) & (t == 0)).sum()),
             ess_control=_ess(w[t == 0]), max_abs_smd=float(np.nanmax(smd)),
             mean_abs_smd=float(np.nanmean(smd)), max_ecdf=float(np.nanmax(ecdf)))
    if info:
        r.update(status=info.get("status"), mip_gap=info.get("mip_gap"),
                 objective=info.get("objective"))
    return r


def run_python():
    import fastmatchit as fm
    rows = []
    for ds in SETS:
        d = data(ds)
        f = DATASETS[ds]["formula"]
        for seed in SEEDS:
            t0 = time.perf_counter()
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                m = fm.matchit(f, data=d, method="genetic", pop_size=POP, random_state=seed)
            rows.append(_row(ds, "genetic", seed, m, time.perf_counter() - t0))
        for tol in TOLS:
            t0 = time.perf_counter()
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    m = fm.matchit(f, data=d, method="cardinality", tols=tol, time=TIME)
                except ValueError as e:
                    rows.append(dict(dataset=ds, method="cardinality", setting=tol,
                                     status=f"error: {e}"))
                    continue
            rows.append(_row(ds, "cardinality", tol, m, time.perf_counter() - t0,
                             (m.solver_info or [{}])[0]))
    return pd.DataFrame(rows)


R_CODE = r"""
suppressMessages({library(MatchIt); library(jsonlite)})
out <- list()
ess <- function(w) { w <- w[w > 0]; if (length(w)) sum(w)^2 / sum(w^2) else 0 }
row <- function(ds, method, setting, m, secs, status = NA, gap = NA) {
  s <- summary(m)$sum.matched
  s <- s[rownames(s) != "distance", , drop = FALSE]          # by name: no score row here
  smd <- abs(s[, "Std. Mean Diff."])
  ecdf <- if ("eCDF Max" %in% colnames(s)) s[, "eCDF Max"] else NA
  w <- m$weights; t <- m$treat
  list(dataset = ds, method = method, setting = setting, seconds = secs,
       matched_treated = sum(w > 0 & t == 1), matched_control = sum(w > 0 & t == 0),
       ess_control = ess(w[t == 0]), max_abs_smd = max(smd, na.rm = TRUE),
       mean_abs_smd = mean(smd, na.rm = TRUE), max_ecdf = max(ecdf, na.rm = TRUE),
       status = status, mip_gap = gap)
}
for (k in seq_along(files)) {
  d <- read.csv(files[[k]], row.names = 1, stringsAsFactors = TRUE)
  f <- as.formula(formulas[[k]]); ds <- names(files)[k]
  for (seed in seeds) {
    t0 <- proc.time()[["elapsed"]]
    r <- tryCatch({ set.seed(seed)
      m <- suppressWarnings(matchit(f, data = d, method = "genetic", pop.size = pop))
      row(ds, "genetic", seed, m, proc.time()[["elapsed"]] - t0) },
      error = function(e) list(dataset = ds, method = "genetic", setting = seed,
                               status = paste("error:", conditionMessage(e))))
    out[[length(out) + 1]] <- r
  }
  for (tol in tols) {
    t0 <- proc.time()[["elapsed"]]
    r <- tryCatch({
      m <- suppressWarnings(matchit(f, data = d, method = "cardinality", tols = tol,
                                    time = tlim, solver = "highs"))
      # MatchIt does not return the solver status or gap of the integer program
      row(ds, "cardinality", tol, m, proc.time()[["elapsed"]] - t0, "not reported by MatchIt") },
      error = function(e) list(dataset = ds, method = "cardinality", setting = tol,
                               status = paste("error:", conditionMessage(e))))
    out[[length(out) + 1]] <- r
  }
}
writeLines(toJSON(out, auto_unbox = TRUE, digits = NA, na = "null"), outfile)
"""


def run_r(rscript):
    files = {ds: (HERE.parent / "fixtures" / "data" / DATASETS[ds]["file"]).as_posix() for ds in SETS}
    with tempfile.TemporaryDirectory() as td:
        outfile = (pathlib.Path(td) / "out.json").as_posix()
        head = (f"files <- list({', '.join(f'{k} = {json.dumps(v)}' for k, v in files.items())})\n"
                f"formulas <- list({', '.join(json.dumps(DATASETS[k]['formula']) for k in SETS)})\n"
                f"seeds <- c({', '.join(map(str, SEEDS))}); pop <- {POP}\n"
                f"tols <- c({', '.join(map(str, TOLS))}); tlim <- {TIME}\n"
                f"outfile <- {json.dumps(outfile)}\n")
        f = pathlib.Path(td) / "run.R"
        f.write_text(head + R_CODE)
        r = subprocess.run([rscript, str(f)], capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(r.stderr[-3000:])
        return pd.DataFrame(json.loads(pathlib.Path(outfile).read_text()))


if __name__ == "__main__":
    out = pathlib.Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    run_python().to_csv(out / "stochastic_python.csv", index=False)
    if len(sys.argv) > 2:
        run_r(sys.argv[2]).to_csv(out / "stochastic_r.csv", index=False)
    print("wrote", out)
