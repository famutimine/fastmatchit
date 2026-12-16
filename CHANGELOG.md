# Changelog

## 0.1.5 (2026-12-15)

* Formulas accept R's `.` for every column except the treatment, with `- name` to remove
  columns, e.g. `"treat ~ . - id - re78"` or `"treat ~ . - (id + re78)"`. The stored
  formula (`m.formula`) shows the expansion.

## 0.1.4 (2026-12-15)

* Documentation only: the README gains a Motivation section, a DOI badge (Zenodo) and a PyPI
  badge. The code is the same as 0.1.2.

## 0.1.3 (2026-12-15)

* Documentation only: the install instructions now use `pip install fastmatchit` and
  `uv add fastmatchit`, and links to the benchmark kit, the tests and the usage guide point
  to the GitHub repository, so they work on PyPI. The code is the same as 0.1.2.

## 0.1.2 (2026-12-15)

* Lower memory use for large data (tens of millions of rows): the propensity score model
  builds its design matrix in row blocks, simple formulas skip formulaic's copies, the
  covariate frame is no longer copied, `summary()` builds one covariate column at a time,
  and `estimate_effect()` uses block-wise algebra. Results are unchanged.
* Plots: legends never cover data (placed above the panels); the Love plot legend explains the
  threshold line and the zero line; variance-ratio Love plots use a default threshold of 2,
  plain tick labels and leave out binary variables (where the ratio is undefined); QQ panels
  label both axes; the jitter plot explains point sizes; titles no longer collide with legends.
* Fixed: nearest neighbor matching broke exact ties in the propensity score differently from
  R when the treated unit sat inside a block of controls with the same score (common with
  categorical covariates). Ties are now broken by R's rule, and the propensity score is computed
  so that units with the same covariates get bitwise identical scores, as in R.
* Fixed: optimal matching with `ratio` above the number of controls per treated unit no longer
  stalls; it gives R's solution (some treated units get fewer controls), using an exact
  assignment of controls to treated "slots".
* Fixed: subclassification with `min_n` larger than the data allow now raises R's error
  instead of looping.
* Fixed: text columns read by pandas 3 (dtype `str`) are treated as categorical variables.
* New validation suite: 230 configurations on 5 datasets compared with R MatchIt 4.8.2
  (tests/test_validation.py).
* Faster optimal full matching on propensity scores (fewer initial candidate edges; the
  optimality certificate adds any that are needed).

## 0.1.1 (2026-12-15)

* `estimate_effect()` (also `MatchIt.estimate_effect()`): treatment effect by g-computation on a
  weighted outcome regression with cluster-robust or HC standard errors, as recommended in the
  MatchIt "Estimating Effects" vignette. Results are identical to R's `lm()`, `sandwich` and
  `marginaleffects`, with no extra Python library needed.
* Publication-style plots: Okabe-Ito colorblind-safe colors, Love plot with a choice of
  statistic (`smd`, `var_ratio`, `ecdf_mean`, `ecdf_max`) and threshold shading, a new mirrored
  propensity score overlap plot (`type="overlap"`), binary covariates shown as proportions,
  automatic paging of covariates.
* Usage guide (`docs/USAGE.md`) covering every method and option; every example is tested.
* Benchmark kit for reproducing the comparison with R MatchIt.

## 0.1.0 (2026-12-13)

* First release: all MatchIt matching methods, distance options, balance summaries, plots,
  `match_data()` and `get_matches()`.
