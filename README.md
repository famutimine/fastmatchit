# fastmatchit

[![PyPI](https://img.shields.io/pypi/v/fastmatchit)](https://pypi.org/project/fastmatchit/) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25266189.svg)](https://doi.org/10.5281/zenodo.25266189)

Python matching for observational studies, based on R's **MatchIt**. The package
includes balance diagnostics, matched-data helpers and estimation of treatment
effects. Agreement with MatchIt depends on the design and the platform. The
validation summary below distinguishes agreement in individual matches from
agreement in objective values and aggregate statistics.

```python
import fastmatchit as fm

d = fm.load_lalonde()
m = fm.matchit("treat ~ age + educ + race + married + nodegree + re74 + re75",
               data=d, method="nearest", caliper=0.2, ratio=2)
print(m)                              # like print(m) in R
s = m.summary(improvement=True)       # summary(m, improvement = TRUE)
s.plot()                              # Love plot
m.plot(type="qq")                     # "qq", "ecdf", "density", "jitter", "histogram"
md = m.match_data()                   # match.data()
gm = m.get_matches()                  # get_matches()
m.estimate_effect("re78")             # lm() + sandwich + avg_comparisons(), built in
```

## Install

```bash
pip install fastmatchit
```

With uv, use `uv add fastmatchit` in a uv project, or `uv pip install fastmatchit` in any
environment.

It runs on Windows, macOS and Linux with Python 3.10 or later. Dependencies: numpy,
scipy, pandas, numba, formulaic, scikit-learn and matplotlib.

## What's covered

| R MatchIt | fastmatchit | Engine |
|---|---|---|
| `method = "nearest"` | `method="nearest"` | Numba greedy kernels; union-find "next free control" index; KD-trees for large multivariate problems |
| `"optimal"` | `"optimal"` | Exact O(n log n) min-cost flow on a line for propensity scores; sparse assignment with LP-duality certificate otherwise; HiGHS for variable ratio |
| `"full"` | `"full"` | Exact min-weight edge cover (certified sparse assignment); HiGHS on optmatch's network when min/max controls or omit fraction are set |
| `"quick"` | `"quick"` | Port of quickmatch/scclust (nearest-neighbor graph plus inwards-updating seeds) |
| `"genetic"` | `"genetic"` | GenMatch-style genetic algorithm; every fitness evaluation is a compiled match |
| `"cem"` (with `k2k`) | `"cem"` | Sturges, FD, Scott, quantile or user cutpoints; `grouping`; `k2k` with any metric |
| `"exact"` | `"exact"` | Hash strata |
| `"cardinality"` | `"cardinality"` | Cardinality and profile matching as a MILP (HiGHS via scipy) |
| `"subclass"` | `"subclass"` | Quantile subclasses plus R's `min.n` "scoot" rule |
| `NULL` | `None` | Propensity score and discard only |

**Distance options.** `glm` (links: logit, probit, cloglog, log, cauchit and their
`linear.*` versions), `gam` (penalized splines with `s()` terms), `gbm`, `lasso`,
`ridge`, `elasticnet` (CV with the 1-SE rule), `rpart`, `randomforest` (out-of-bag
probabilities, as in R), `nnet` (`distance_options={"size": k}`), `cbps` (over-identified
GMM), `bart` (compiled probit BART), `mahalanobis`, `robust_mahalanobis`, `euclidean`,
`scaled_euclidean`, a numeric vector, or an N1 x N0 / N x N distance matrix.

**Arguments.** `estimand` (ATT/ATC/ATE), `exact`, `mahvars`, `antiexact`, `discard`,
`reestimate`, `s_weights`, `replace`, `m_order` (largest, smallest, random, data,
closest, farthest), `caliper` (distance and/or covariates, including negative values),
`std_caliper`, `ratio`, `min_controls`/`max_controls`, `reuse_max`, `unit_id`,
`normalize`, `include_obj`, `random_state`. Method-specific options go in as keywords
(`subclass`, `min_n`, `cutpoints`, `grouping`, `k2k`, `k2k_method`, `tols`, `std_tols`,
`time`, `omit_fraction`, `mean_controls`, `pop_size`, `max_generations`, ...).
R-style dotted names such as `min.controls` also work.

**Outputs.** `weights`, `subclass`, `distance`, `discarded`, `match_matrix`, `X`,
`model`, `obj`, `q_cut`, `nn` (sample sizes), `summary()` (all MatchIt statistics:
SMD, variance ratio, eCDF mean/max, standardized pair distance, % improvement,
interactions, `addlvariables`, per-subclass tables), `plot()`, `match_data()`,
`get_matches()`, `add_s_weights()`, `rbind_matchdata()`, and `mahalanobis_dist()` and
related helpers.

Formulas follow R: `"treat ~ age + I(age^2) + factor(married) + np.log(re74 + 1)"`, and
`"treat ~ . - (id + re78)"` uses every column except `id` and `re78`.

## Validation against R MatchIt

The test suite compares fastmatchit with R MatchIt 4.8.2 (optmatch 0.10.8, quickmatch 0.2.3,
scclust 0.2.5, R 4.6.1) on 5 datasets and 50 configurations each (250 comparisons), and
classifies every comparison in a [case ledger](https://github.com/famutimine/fastmatchit/tree/main/tests/validation):

| Category | Windows 11 | Linux |
|---|---|---|
| Identical pairs or subclasses, weights and balance table | 182 | 184 |
| Equal weights and balance, other pairs | 5 | 4 |
| Nearest neighbor: tie at the first divergent unit, including one separate R check on Linux | 4 | 3 |
| Optimal and full: lower total distance than optmatch (which rounds distances) | 34 | 34 |
| Optimal and full: equal total distance | 10 | 10 |
| Different retention (GGI, full matching with `max_controls`) | 1 | 1 |
| Both packages stop with the same error | 7 | 7 |
| Replayed ties (six generalized full matches and one k:k CEM) | 7 | 7 |

The replay checks both designs. Tied choices can produce different weights and outcome contrasts. The Cauchit fit on GGI agrees on pairs and weights but has a separating indicator. See tests/validation/README.md for details.

Genetic matching (balance over seeds) and cardinality matching (equal sample sizes in eight feasible comparisons) are compared
separately, and `estimate_effect()` agrees with `lm()` + `marginaleffects::avg_comparisons()` +
`sandwich` and its default CR2 standard errors with `clubSandwich` to relative tolerance 2e-6 on identical
matched sets. For supported optimal and full matching paths, inspect the solver status and any reported additive bound in
`m.solver_info`.

To repeat all checks against the saved R reference results (no R needed), clone the
[GitHub repository](https://github.com/famutimine/fastmatchit) and run `pytest tests/`.

## Performance and reproducibility

Version 0.1.11 processes coarsened exact matching keys in blocks. Before
the integer key can overflow, the algorithm replaces distinct prefixes
with their sorted ranks. The tests cover cutpoint boundaries, extreme
combinations of bin counts and subclass ordering.

The repository includes the validation ledgers and benchmark records.
See [the experiment guide](benchmark/REPRODUCE.md) for measurement
boundaries, hardware requirements and reproducible commands. Runtime and
peak memory depend on the design, available memory and thread settings.

## Notes

- `genetic` runs one full match per candidate. Cost ~ `pop_size x generations x
  (one match)`, so lower `pop_size` for very large data.
- `cardinality` is a MILP. Use `time=` to cap solver time. Check the status and gap before
  interpreting a feasible incumbent as an optimum.
- Constrained full matching (`min_controls`, `max_controls`, `omit_fraction`) and
  variable-ratio optimal matching use an LP solver (HiGHS). They report a Lagrangian lower bound
  and are slower than the unconstrained paths at millions of rows.
- `bart` is MCMC (75 trees x 4 chains by default). Use `distance_options=dict(n_chains=1)`
  for speed.

The [usage guide](https://github.com/famutimine/fastmatchit/blob/main/docs/USAGE.md) covers every method, option and plot, with
the matching R code for each.

License: GPL-3.0-or-later, except the files translated from the R package Matching, which are GPL-3.0-only (so the package as a whole is distributed under GPL version 3). Parts of the code are translated from R packages under GPL (>= 2), GPL (>= 3), GPL-3 and MIT licenses; see [docs/PROVENANCE.md](https://github.com/famutimine/fastmatchit/blob/main/docs/PROVENANCE.md).
