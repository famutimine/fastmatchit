# fastmatchit

[![PyPI](https://img.shields.io/pypi/v/fastmatchit)](https://pypi.org/project/fastmatchit/) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25266189.svg)](https://doi.org/10.5281/zenodo.25266189)

A Python port of R's **MatchIt**, built to scale. It covers every matching method,
every distance option, and all balance summaries, plots and matched-data helpers, and it
runs on millions of rows. Against MatchIt 4.8.2, 181 of 250 validation configurations gave
identical results; the others are documented case by case (ties broken differently, solutions
of lower or equal total distance, shared errors and a few unresolved differences) in the
validation ledger and the accompanying paper.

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

## Motivation

Matching is a standard way to build comparable treated and control groups in observational
studies, and R's MatchIt (Ho, Imai, King and Stuart 2011) is the implementation most applied work
relies on. Much of that work now happens in Python, on electronic health records, insurance claims
and registries with millions of patients. Three gaps motivated fastmatchit:

1. **Results that agree with R.** A matched sample should not depend on the language used to
   build it. Existing Python libraries cover parts of MatchIt. On the benchmark data, for basic
   nearest neighbor matching with the same settings, four of the six other packages tested
   (cohortmatch, psmpy, pysmatch and causalml) returned different matched samples than R, while
   pymatchit-causal and match-stream reproduced R's weights. fastmatchit follows MatchIt's
   algorithms, defaults and tie rules, and covers optimal and full matching as well.
2. **Scale.** In the first comparison (December 2026), none of the five other packages tested
   then (pymatchit-causal, cohortmatch, psmpy, pysmatch and causalml) finished 1:1 nearest
   neighbor matching without replacement at 1,000,000 units: each ran out of memory or hit the
   time limit. fastmatchit took 1.9 seconds and returned R's weights. match-stream, added
   later, was compared up to 100,000 units only. R MatchIt itself needs
   minutes to hours for several methods at that size, and its optimal and full matching ran out
   of memory at 100,000 units.
3. **One workflow.** Moving data to R and back adds steps, copies of sensitive data and room for
   error. fastmatchit keeps matching, balance checks, plots and effect estimation in Python.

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
| Identical pairs or subclasses, weights and balance table | 181 | 184 |
| Equal weights and balance, other pairs | 5 | 4 |
| Nearest neighbor: verified tie at the first divergent unit | 4 | 2 |
| Optimal and full: lower total distance than optmatch (which rounds distances) | 34 | 34 |
| Optimal and full: equal total distance | 10 | 10 |
| Different retention (GGI, full matching with `max_controls`) | 1 | 1 |
| Both packages stop with the same error | 7 | 7 |
| Unresolved (quick: scclust's tie order; k:k CEM on GGI; Cauchit link on GGI) | 8 | 8 |

Genetic matching (balance over seeds) and cardinality matching (same optimal sizes) are compared
separately, and `estimate_effect()` agrees with `lm()` + `marginaleffects::avg_comparisons()` +
`sandwich` to 1e-11, and its default CR2 standard errors with `clubSandwich`, on identical
matched sets. For optimal and full matching an LP dual bound certifies the returned cost to
within a reported additive tolerance; the status and bound of every solve are in
`m.solver_info`.

To repeat all checks against the saved R reference results (no R needed), clone the
[GitHub repository](https://github.com/famutimine/fastmatchit) and run `pytest tests/`.

## Speed

Measured on a desktop PC (AMD Ryzen 5 5600G, 6 cores and 12 threads, 16 GiB RAM, Windows 11)
with Python 3.12.9 and R 4.6.1 (MatchIt 4.8.2, optmatch 0.10.8), fastmatchit 0.1.6 (the optimal and full matching
cells, whose code changed in 0.1.7, were repeated with 0.1.8: same matched counts, first calls
0.93 to 1.04 times these at 100,000 units and above). Both programs were timed in fresh processes, one thread each
(R uses CRAN's reference BLAS); times are the first call of `matchit()` in a new process, after
import, including propensity score estimation. fastmatchit times are medians of three processes;
R times above 100,000 units come from one process. The paper's Table 6 and
`benchmark/results_paper` give every measurement, including steady-state calls and runs with all
threads.

1,000,000 units (280,132 treated, 719,868 control):

| Method | fastmatchit | R MatchIt | Speedup | Agreement |
|---|---|---|---|---|
| nearest | 2.4 s | 42 s | 18x | identical weights |
| nearest, caliper 0.1 | 2.1 s | 8.7 s | 4.1x | identical weights |
| nearest, 2:1 | 2.4 s | 675 s | 283x | identical weights |
| nearest, with replacement | 2.1 s | 3.8 s | 1.8x | identical weights |
| nearest, exact on a factor | 2.2 s | 205 s | 93x | identical weights |
| nearest, Mahalanobis | 157 s | not finished within 3 hours |  |  |
| nearest, Mahalanobis within 200 blocks | 11 s | 51 s | 4.5x | identical weights |
| optimal pair | 3.0 s | out of memory at 100,000 |  |  |
| full | 8.5 s | out of memory at 100,000 |  |  |
| quick | 2.2 s | 9.7 s | 4.4x | identical weights |
| subclass | 1.5 s | 4.2 s | 2.8x | identical weights |
| cem | 0.5 s | 1.3 s | 2.5x | identical weights |
| `summary()` | 5.1 s | 6.5 s | 1.3x | identical weights |

Where R finished, the weights were identical. At 1,000 units the comparison depends on the
method: R's first call is faster for nearest neighbor matching (about 0.11 s against 0.27 s, most
of it loading fastmatchit's cached compiled kernels), and fastmatchit is faster for optimal, full,
subclassification and coarsened exact matching. Importing fastmatchit takes about 2 s, and the
very first call after installation compiles and caches its kernels (3 to 7 s).

### 22 million units

fastmatchit alone on 2,000,000 treated and 20,000,000 control units with 20 covariates, all
threads, one run per method: 4 seconds (exact matching) to about 5 minutes (full matching and
`summary()`), with a sampled peak memory of about 8.4 GiB; most of the time of the propensity
score methods is the logistic regression on 22 million rows. `estimate_effect()` after nearest
neighbor matching gave 1.9996 (CR2 standard error 0.0010) against a simulated effect of 2. The
paper's Table 7 lists every configuration.

The kit that reproduces these results (fixed seeds, data checksums, package versions) is in the
[benchmark folder of the GitHub repository](https://github.com/famutimine/fastmatchit/tree/main/benchmark).

## Notes

- `genetic` runs one full match per candidate. Cost ~ `pop_size x generations x
  (one match)`, so lower `pop_size` for very large data.
- `cardinality` is a MILP. It's exact, but solve time grows quickly with n; use `time=`
  to cap it.
- Constrained full matching (`min_controls`, `max_controls`, `omit_fraction`) and
  variable-ratio optimal matching use an LP solver (HiGHS). They report a Lagrangian lower bound
  and are slower than the unconstrained paths at millions of rows.
- `bart` is MCMC (75 trees x 4 chains by default). Use `distance_options=dict(n_chains=1)`
  for speed.

The [usage guide](https://github.com/famutimine/fastmatchit/blob/main/docs/USAGE.md) covers every method, option and plot, with
the matching R code for each.

License: GPL-3.0-or-later, except the files translated from the R package Matching, which are GPL-3.0-only (so the package as a whole is distributed under GPL version 3). Parts of the code are translated from R packages under GPL (>= 2), GPL (>= 3), GPL-3 and MIT licenses; see [docs/PROVENANCE.md](https://github.com/famutimine/fastmatchit/blob/main/docs/PROVENANCE.md).
