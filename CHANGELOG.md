# Changelog

## 0.1.11

* Use orthogonal solves for the Cauchit link and flag separating indicators.
* Check tied generalized full and k:k CEM decisions against R and add crossed-score tests.
* Encode CEM strata in row blocks with mixed-radix integer keys. Compress
  the sorted prefix before it can overflow. Preserve sorted subclass labels.
* Reuse finite-value checks for large float columns to obtain bin ranges.
  Avoid deep-copying the model frame and repeated sorting of the same prefixes.
* Add tests for boundaries, ordered labels, overflow, strided arrays and
  non-finite inputs. The matching interface and dependencies are unchanged.

## 0.1.10 (2026-12-21)

* Reject nonfinite score vectors before matching. A missing score or infinite score
  now raises `ValueError`. Matrix distances can still use infinity for forbidden edges.
* Reject missing or infinite calipers, nonfinite numeric caliper variables and
  non-Boolean `replace` values. Pass `None` to omit a caliper.
* Validate sampling weights before fitting or matching. Supply one finite, nonnegative
  weight per row and positive total weight in each treatment group.
* Check both steady CPU measurements in the Python-only replication step. Document
  the archive layout and distinguish historical paper measurements from fresh runs.

## 0.1.9 (2026-12-21)

* `estimate_effect()`: covariates are centered at an observed target unit before the weighted
  mean of the deviations is removed, so a covariate that is constant in the target group (for
  example a reversed binary coding, or a constant column) no longer leads to a false
  nonestimability error.
* `estimate_effect()` with CR2: the coefficient table no longer reports standard errors when
  inference on the effect is withheld, and each reported coefficient is checked for variance
  carried by unobservable directions (`diagnostics["coefficient_lost_variance_shares"]`);
  `diagnostics["df_upper_bound"]` reports the upper bound used in the df range check.
* Replication driver: `--tables-only` no longer requests an obsolete stored file; the
  Python-only part checks every timed call (positive finite times, two steady calls,
  nonnegative CPU time, matched count, the complete method grid) and writes no summary when a
  cell fails. New tests run the complete command on a copy of the archive.

## 0.1.8 (2026-12-20)

* **Fixed: estimability and inference depended on the origin of a covariate.** Shifting a
  covariate by a large constant could make a nonestimable effect pass the check, or remove
  valid inference from a supported design. Covariates are now centered at their weighted mean
  in the target group of the estimand and scaled before the interacted regression is formed, so
  the effect is the coefficient of the treatment and the estimability test, fit, standard error
  and df do not depend on the origin or units of any covariate, on the ordinary and the
  block-wise paths. The coefficient table and contrast are still reported for the original
  covariates.
* **CR2: no default inference when the variance of an exactly fitted observation enters the
  effect.** The previous 1% threshold on the working-model share is replaced by a numerical
  tolerance (1e-8): the variance of a unit fitted exactly within its subclass (for example the
  only treated or control unit in a covariate cell) is not identified, and a small share under
  the identity working model can hide a large share under heteroskedasticity. The diagnostic is
  labelled as a working-model quantity (`working_model`). Satterthwaite df outside [1, rank]
  are treated as a numerical failure.
* **Solver records:** `duality_gap` is always the returned cost minus the reported lower bound,
  computed after tie-breaking, pruning and fallbacks. In unconstrained full matching it was the
  residual of the intermediate assignment; that quantity is now `assignment_residual`.
* **Comparison with other Python packages:** match-stream and its dependencies are pinned in
  `benchmark/pylibs/requirements-pylibs.txt`. The launcher checks that every requested package
  imports and every input exists before timing, exits nonzero on unexpected failures or an
  incomplete grid, records every attempt (including failed and skipped cells) with exit status,
  standard error file and run metadata, distinguishes a package declining a configuration by
  its memory policy from a failed allocation, checks the weights of every timed call, and with
  `--append` replaces only the rerun cells, verified through staging files.
* **Replication checks:** the stochastic validator checks the exact set of cases, every
  reported metric, the permitted solver status and the specific documented failure of each
  program; a zero Python time fails, while a zero R time is reported as censored at the clock
  resolution and excluded from ratios. Figure 3's plotted observations are compared with a
  committed record. Generated tables are numbered as in the manuscript. R tie distances are
  stored as exact doubles.
* **Metadata:** the README no longer states unqualified agreement with R; the citation file
  lists the concept DOI only (version DOIs are in the release history below).

## Release identifiers

| Version | Version DOI |
|---|---|
| 0.1.8 | 10.5281/zenodo.25483045 |
| 0.1.7 | 10.5281/zenodo.25456866 |
| 0.1.6 | 10.5281/zenodo.25437412 |
| Concept (all versions) | 10.5281/zenodo.25266189 |

## 0.1.7 (2026-12-20)

* **Fixed: estimability check depended on units.** A nonestimable contrast in a covariate
  measured in very small units (1e-7 and below) passed the check because the test was absolute
  on small columns. Estimability is now judged in equilibrated coordinates (unit-norm weighted
  columns) with a rank-revealing factorization, on the ordinary and the large-data paths, with
  zero columns handled explicitly. The outcome regression is also solved in equilibrated
  coordinates.
* **CR2 guard.** When a singular cluster block carries part of the contrast (for example a
  covariate cell with a single control, which the interacted regression fits exactly), CR2
  cannot estimate that part of the variance. If the unestimated share exceeds 1%, the estimate
  is returned without standard error, test or interval, with an explanation; the share,
  maximum leverage and smallest cluster are in `EffectResult.diagnostics`. CR2 df below 4 give a
  warning; undefined df give no inference (no normal fallback).
* **`EffectResult.to_frame()`** reports `statistic`, `distribution` and `df` instead of a column
  named `z`; the few-cluster note no longer mentions normal intervals.
* **Fixed: an invalid lower bound in constrained full matching.** The bound was the restricted LP
  objective, which can exceed the optimum when distances span many orders of magnitude. It is now
  the Lagrangian bound of the flow LP evaluated at the solver's node potentials, with arc
  capacities, a deduction for omitted arcs (flow cap times tolerance) and a rounding allowance;
  the result is labelled optimal only when the gap is within the stated allowance. Pair and
  unconstrained full matching use the corresponding assignment bound. `duality_gap`,
  `allowance` and `flow_cap` are reported.
* **Exact slot assignment without a bonus.** Constrained full matching with at most one
  treated unit per control is solved as a square assignment with filler rows, so no large bonus
  can swamp small distances; the bonus remains only to recover a partial matching when the
  constraints cannot be met. This branch, and the exact line algorithm, return no LP lower bound,
  and `solver_info` says so (`lower_bound` is `None`, with a `certificate` note).
* **Replication:** the driver fails on duplicate or nonfinite speed records, on stochastic
  records with serialized errors or wrong case counts, and on missing R packages (preflight
  `benchmark/check_r_packages.R`); `benchmark/install_r_packages.R` installs every R package used;
  the generated tables are committed in `replication/tables/` and a test regenerates and compares
  them; the competitor launcher records per-process designs (`per_process.csv`), and
  match-stream is added to the comparison with other Python packages.
* **Metadata:** the citation file and README badge use the concept DOI (the 0.1.3 DOI was left
  over); the Zenodo metadata records GPL-3.0-only for the combined work with the component terms.

## 0.1.6 (2026-12-19)

* **Fixed: infeasible optimal pair matching was reported as optimal.** With antiexact
  restrictions or infinite distances that violate Hall's condition, the solver dropped rows,
  priced the rest and reported `optimal` with a zero gap. It now returns the largest possible
  matching of minimum cost at that size, solved on the complete set of allowed pairs, with the
  status `optimal (maximum partial matching)`, `n_required`/`n_matched` and a warning.
  Infeasible constrained full matching is flagged as `infeasible (partial matching returned)`.
* **Fixed: tie breaking could raise the cost.** The fewest-edge search used edges within the
  certification tolerance and could replace a zero-cost cover by one costing 1e-10. A
  secondary design is now accepted only if its cost does not exceed the primary cost beyond
  rounding, with a retry on exact ties. The secondary search is documented as limited to the
  candidate graph.
* **Fixed: dense constrained full matching lost small costs.** The bonus that keeps required
  slots filled swamped distances of order 2^-60; distances are now normalized first.
* **Certificates report a lower bound** (`lower_bound` in `solver_info`), and the returned
  design is checked against it after tie breaking. The search for omitted arcs in constrained
  full matching is repeated with a larger per-unit limit when filtering arcs already in the
  graph could hide a violation.
* **`estimate_effect()` refuses nonestimable contrasts** (checked against the row space of the
  weighted design before aliased columns are dropped) and adds `vcov="CR2"`: the bias-reduced
  cluster-robust estimator with Satterthwaite degrees of freedom, as in clubSandwich, which is
  now the default for matched sets. `vcov="cluster"` keeps the HC1 estimator of MatchIt's
  vignette. A coverage study (benchmark/inference) motivates the change.
* **`ratio` is now ignored with a warning** for methods that do not use it, like the other
  general arguments, as in MatchIt.
* **Validation ledger:** balance tables compared by row and column name; structure must be
  available to be "identical"; subclass-companion differences counted; R-side distances for
  covariate-distance ties (tests/validation/r_ties.R); errors compared by documented condition;
  the grid and the stored R results must have exactly the same keys.
* **Stochastic comparison:** 30 seeds; balance rows selected by name (a covariate was dropped
  in some rows before); the stale cardinality row replaced.
* **Benchmarks and replication:** the competitor benchmark uses the same protocol for every
  package (fresh processes, first and steady calls) and its launcher is fixed and tested; the
  replication driver fails when a worker records a failure or a cell is missing, and its quick
  mode allows enough time for R's full matching; tables and quoted numbers are generated from
  the stored results (replication/make_tables.py).
* **License terms clarified:** files translated from Matching (GPL-3, version 3 only) are
  GPL-3.0-only; the license expression is `GPL-3.0-or-later AND GPL-3.0-only`.

* **Fixed: full matching could miss an available optimum.** A fixed per-edge tie-breaking
  penalty of 1e-12 made the result depend on the scale of the distances (with distances
  around 1e-13, a cover of cost 1e-13 was returned instead of a zero-cost cover). Optimal and
  full matching now optimize the original distances and break ties lexicographically
  (fewest edges or arcs among the optimal solutions, found on the zero-reduced-cost edges).
  Results are invariant to rescaling the distances. On data with tied scores a different, equally
  optimal, full match can be returned than in 0.1.5 (for example on the LaLonde data: same
  total distance, ATT 1891 instead of 1907).
* **Optimality certificates are explicit.** Every optimal, full and cardinality subproblem
  records its status, objective, smallest reduced cost, duality gap, tolerance and rounds in
  `MatchIt.solver_info`. Tolerances are relative to the largest candidate distance. A
  subproblem that cannot be certified (numerical failure or the round limit) raises
  `fastmatchit.CertificationWarning` instead of being returned silently. The constrained
  flow solver now scales costs before calling HiGHS and checks complementary slackness
  correctly. Cardinality matching that reaches its time limit is reported with its MIP gap.
* **Fixed: the one-thread setting was ignored by KD-tree queries** (`workers=-1`) in
  Mahalanobis nearest neighbor, optimal, full and quick matching. All parallel code now uses
  `fastmatchit.set_num_threads()` / `FASTMATCHIT_NUM_THREADS` (also `NUMBA_NUM_THREADS`,
  `OMP_NUM_THREADS`), including random forests.
* **Fixed: the KD-tree path of multivariate nearest neighbor matching broke exact ties
  differently from the scan path.** Both now use the same total order (distance, then scan
  rank gap, then side), and the tree path re-queries when ties may extend beyond its candidate
  list.
* **Options are validated.** Unknown keyword arguments raise an error with a suggestion
  (`max_contorls` -> `max_controls`); options that do not apply to the method, unsupported
  solver choices and invalid values (for example `tol=-1`) are rejected. The options used are
  in `MatchIt.options`.
* **Inference guards in `estimate_effect()`.** Cluster-robust standard errors with fewer than
  two clusters are refused; fewer than 20 clusters or leverage-one observations give a warning;
  a negative or zero contrast variance gives no standard error, test or interval (with a
  warning) instead of being truncated to zero; no residual degrees of freedom is an error. The
  result now holds the contrast vector, the cluster counts, the residual degrees of freedom and
  any notes.
* **GLM accuracy.** Ill-conditioned or rank-deficient propensity score designs are solved by an
  orthogonal method (SVD, or blockwise QR for large data) instead of the normal equations, with
  a warning. As in R's `glm.fit`, a first iteration without valid fitted values is an error, and
  fitted probabilities of 0 or 1 give a warning.
* An empty cardinality match is an error. Zero-variance variance ratios no longer emit a
  division warning.
* Source code is ASCII only.
* **License corrected to GPL-3.0-or-later**: `_quick.py` and `_genetic.py` translate code from
  R packages licensed GPL (>= 3) and GPL-3 (quickmatch, scclust, Matching).
  `docs/PROVENANCE.md` lists every translated source and bundled dataset with its license.
* The source distribution includes the tests with their R reference results, the R scripts
  that generate them, the benchmark scripts, the replication script and the documentation.
* Validation: a case ledger classifies every comparison with R (identical, equal weights with
  other pairs, tie at the first divergence with a trace, lower/equal total distance, different
  retention, same error, unresolved); pairs and subclasses are compared, not only weights.
  New configurations: negative covariate calipers, `unit_id`, log and Cauchit links (250
  comparisons). Effect estimates are checked against `marginaleffects::avg_comparisons()` on
  identical matched sets.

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
