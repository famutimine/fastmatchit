# fastmatchit

[![PyPI](https://img.shields.io/pypi/v/fastmatchit)](https://pypi.org/project/fastmatchit/) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25266189.svg)](https://doi.org/10.5281/zenodo.25266189)

A Python port of R's **MatchIt**, built to scale. It covers every matching method,
every distance option, and all balance summaries, plots and matched-data helpers. It
gives the same results as R MatchIt (checked against versions 4.7.2 and 4.8.2) and runs on
millions of rows.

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
   build it. Existing Python libraries cover parts of MatchIt, but on the benchmark data four of
   the five tested (cohortmatch, psmpy, pysmatch and causalml) returned different matched samples
   than R for basic nearest neighbor matching with the same settings. fastmatchit follows
   MatchIt's algorithms, defaults and tie rules, so the same call gives the same weights.
2. **Scale.** At 1,000,000 units, none of those five libraries (including pymatchit-causal)
   finished 1:1 nearest neighbor matching without replacement: each ran out of memory or hit the
   time limit. fastmatchit took 1.9 seconds and returned R's weights. R MatchIt itself needs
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
with Python 3.12 and R 4.6.1 (MatchIt 4.8.2, optmatch 0.10.8), fastmatchit 0.1.5. The data are
simulated with 8 covariates (6 continuous, 1 binary, 1 four-level factor) and about 28% treated
units. Times are seconds for one `matchit()` call, including propensity score estimation
(`summary` times `summary()` alone). R uses one thread (CRAN's reference BLAS), so fastmatchit
was also limited to one thread; with all 12 threads its times changed by at most 11%.
fastmatchit times are the median of 3 runs; R times are the median of 3 runs up to 100,000
units and one run above. Each R run was limited to 15 minutes.

1,000,000 units (280,132 treated, 719,868 control):

| Method | fastmatchit | R MatchIt | Speedup | Agreement |
|---|---|---|---|---|
| nearest | 1.93 s | 42.3 s | 22x | identical weights |
| nearest, caliper 0.1 | 1.89 s | 8.73 s | 5x | identical weights |
| nearest, 2:1 | 2.22 s | 675 s | 304x | identical weights |
| nearest, with replacement | 1.77 s | 3.78 s | 2x | identical weights |
| nearest, exact on a factor | 1.95 s | 205 s | 105x | identical weights |
| nearest, Mahalanobis | 54.2 s | over 3 hours (time limit) * | over 199x | |
| optimal pair | 2.64 s | out of memory already at 100,000 | | |
| full | 7.37 s | out of memory already at 100,000 | | |
| quick | 1.93 s | 9.73 s | 5x | identical weights |
| subclass | 1.44 s | 4.18 s | 3x | identical weights |
| cem | 0.50 s | 1.33 s | 3x | identical weights |
| `summary()` | 5.00 s | 6.55 s | 1.3x | |

\* Rerun once without the 15-minute limit and with a 3-hour limit instead. At 500,000 units R's
Mahalanobis matching took 3,127 s against 16.7 s for fastmatchit (188x), with identical weights.

Optimal and full matching at sizes R could handle: on 10,000 units, optimal pair matching took
0.025 s (R: 6.5 s) and full matching 0.029 s (R: 148 s). Their matches had lower total distance
than R's (by 0.1% and 29%), because optmatch rounds distances internally; an independent
solver (scipy) confirms that fastmatchit's full match is the exact optimum.

Start-up: `import fastmatchit` takes about 2 s. The first call of a method compiles its kernels
(3 to 7 s on first use after installing, 0.3 to 0.4 s in later sessions, when the compiled code
is cached on disk); later calls are not slowed. The times above exclude this, as R's exclude
loading MatchIt.

### 22 million units

fastmatchit alone (R was not run at this size) on 2,000,000 treated and 20,000,000 control units
with 20 covariates (16 continuous, 2 binary, 2 categorical), same PC, fastmatchit 0.1.5, one
run per method:

| Method | `matchit()` time | Peak memory |
|---|---|---|
| nearest (also with caliper, 2:1, replacement or exact on a factor) | 77 to 83 s | 5.4 GiB |
| optimal pair | 84 s | 5.8 GiB |
| full | 5.0 min | 8.3 GiB |
| quick | 86 s | 6.7 GiB |
| subclass | 71 s | 5.1 GiB |
| exact | 3.8 s | 4.3 GiB |
| cem | 43 s | 9.5 GiB |
| `summary()` after nearest | 5.1 min | 6.1 GiB |
| `estimate_effect()` after nearest | 6.5 s | 7.6 GiB |

Most of the time for the propensity score methods is the logistic regression on 22 million rows.
The estimated effect was 1.9996 (standard error 0.0010) against a true simulated effect of 2.

The complete results (including the run with 12 threads), and the kit that reproduces them (fixed
seed, data checksums, package versions), are in the
[benchmark folder of the GitHub repository](https://github.com/famutimine/fastmatchit/tree/main/benchmark);
the results reported in the paper are in `benchmark/results_paper`.

## Notes

- `genetic` runs one full match per candidate. Cost ~ `pop_size x generations x
  (one match)`, so lower `pop_size` for very large data.
- `cardinality` is a MILP. It's exact, but solve time grows quickly with n; use `time=`
  to cap it.
- Constrained full matching (`min_controls`, `max_controls`, `omit_fraction`) and
  variable-ratio optimal matching use an LP solver (HiGHS). They're exact, but slower
  than the unconstrained paths at millions of rows.
- `bart` is MCMC (75 trees x 4 chains by default). Use `distance_options=dict(n_chains=1)`
  for speed.

The [usage guide](https://github.com/famutimine/fastmatchit/blob/main/docs/USAGE.md) covers every method, option and plot, with
the matching R code for each.

License: GPL-3.0-or-later, except the files translated from the R package Matching, which are GPL-3.0-only (so the package as a whole is distributed under GPL version 3). Parts of the code are translated from R packages under GPL (>= 2), GPL (>= 3), GPL-3 and MIT licenses; see [docs/PROVENANCE.md](https://github.com/famutimine/fastmatchit/blob/main/docs/PROVENANCE.md).
