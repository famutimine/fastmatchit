# fastmatchit 0.1.10 reference manual

## Input validation

Use Boolean values for `replace`. Supply finite score vectors, caliper widths and numeric
caliper variables. Use `None` to omit a caliper. Infinite matrix distances remain available
for forbidden edges. Sampling weights must be a one-dimensional, finite, nonnegative vector
with positive mass in each arm. Individual zero weights are permitted. Rows of zero analysis
weight do not contribute to the outcome regression.

This manual lists every public function and object with its arguments, defaults, return
values, warnings and errors. `docs/USAGE.md` shows the same functions next to the equivalent
R code. All functions are imported from the top-level package: `import fastmatchit as fm`.

## `fm.matchit()`

```python
fm.matchit(formula, data, method="nearest", distance="glm", link="logit",
           distance_options=None, estimand="ATT", exact=None, mahvars=None,
           antiexact=None, discard="none", reestimate=False, s_weights=None,
           replace=False, m_order=None, caliper=None, std_caliper=True, ratio=1,
           verbose=False, include_obj=False, normalize=True, random_state=None,
           **method_options)
```

Matches treated and control units, as `MatchIt::matchit()`. R's dotted argument names
(`min.controls`) are accepted as keywords and translated (`min_controls`).

| Argument | Default | Meaning |
|---|---|---|
| `formula` | | `"treat ~ x1 + x2"`; R idioms `I(x^2)`, `factor(x)`, `log(x)`, `s(x)` (GAM) and `.` with `- name` |
| `data` | | pandas DataFrame. Missing values in the treatment, covariates or sampling weights are an error |
| `method` | `"nearest"` | `"nearest"`, `"optimal"`, `"full"`, `"quick"`, `"genetic"`, `"cem"`, `"exact"`, `"cardinality"`, `"subclass"` or `None` (no matching, for balance before matching) |
| `distance` | `"glm"` | Score model (`"glm"`, `"gam"`, `"gbm"`, `"lasso"`, `"ridge"`, `"elasticnet"`, `"rpart"`, `"randomforest"`, `"nnet"`, `"cbps"`, `"bart"`), a covariate distance (`"mahalanobis"`, `"robust_mahalanobis"`, `"euclidean"`, `"scaled_euclidean"`), a numeric vector of scores, or an N1 x N0 / N x N distance matrix |
| `link` | `"logit"` | For score models: `"logit"`, `"probit"`, `"cloglog"`, `"log"`, `"cauchit"`, or `"linear.<link>"` to match on the linear predictor |
| `distance_options` | `None` | Dict passed to the score model (for example `n_trees`, `seed`) |
| `estimand` | `"ATT"` | `"ATT"`, `"ATC"` or `"ATE"` (methods differ in which they support, as in R) |
| `exact`, `mahvars`, `antiexact` | `None` | Column names (list) or one-sided formula `"~ a + b"` |
| `discard` | `"none"` | `"none"`, `"both"`, `"control"`, `"treated"` or a boolean array |
| `reestimate` | `False` | Re-fit the score after discarding |
| `s_weights` | `None` | Sampling weights: column name or array |
| `replace` | `False` | Nearest neighbor and genetic matching with replacement |
| `m_order` | `None` | `"largest"`, `"smallest"`, `"closest"`, `"farthest"`, `"random"`, `"data"`; default as in R |
| `caliper` | `None` | Number (score caliper) or dict `{"": 0.2, "age": 5}`; negative values require units to be at least that far apart |
| `std_caliper` | `True` | Calipers in standard deviations |
| `ratio` | `1` | Controls per focal unit |
| `normalize` | `True` | Rescale weights as R does |
| `random_state` | `None` | Seed for every random step |

**Method-specific options** (passed as keywords; anything else is an error):

| Method | Options |
|---|---|
| `nearest` | `reuse_max`, `unit_id`, `min_controls`, `max_controls` (variable ratio) |
| `optimal` | `min_controls`, `max_controls`, `tol` (accepted, no effect) |
| `full` | `min_controls`, `max_controls`, `omit_fraction`, `mean_controls`, `tol` (accepted, no effect) |
| `quick` | none |
| `genetic` | `pop_size` (100), `max_generations` (100), `wait_generations` (4), `min_weight`, `max_weight`, `starting_values`, `ks`, `hard_generation_limit`, `use_genetic` |
| `cem` | `cutpoints`, `grouping`, `k2k`, `k2k_method`, `mpower` |
| `exact` | none |
| `subclass` | `subclass` (6), `min_n` (1) |
| `cardinality` | `tols` (0.05), `std_tols` (True), `time` (120 s), `focal`, `solver` (`"highs"` only) |

**Errors.** `TypeError` for an unknown option (with the closest valid name) or a
method-specific option of another method (for example `omit_fraction` with `"nearest"`);
`ValueError` for invalid values, missing data, no matches, an infeasible cardinality problem,
or a score model without valid starting values. General arguments of `matchit()` that the
chosen method does not use (`ratio`, `replace`, `caliper`, `exact`, `mahvars`, `antiexact`,
`discard`, `m_order`) are ignored with a `UserWarning` ("The argument `ratio` is not used with
method = 'full' and will be ignored"), as in MatchIt.

**Warnings.** `UserWarning` for R's warnings (for example fewer controls than treated units);
`RuntimeWarning` from the GLM (non-convergence, fitted probabilities 0 or 1, ill-conditioned
or rank-deficient design); `fm.CertificationWarning` when an optimization subproblem could not
be certified optimal or a cardinality program stopped at its time limit.

**Returns** a `MatchIt` object.

## `MatchIt` object

| Attribute | Meaning |
|---|---|
| `weights` | Matching weights (Series, one per row of `data`) |
| `subclass` | Matched pair or set (categorical Series; NaN = unmatched), where defined |
| `match_matrix` | One row per focal unit, matched unit labels (nearest, optimal, genetic) |
| `distance` | Scores (Series) or `None` |
| `treat`, `discarded`, `s_weights`, `X` | Treatment, discarded flags, sampling weights, covariates |
| `model` | Fitted score model |
| `solver_info` | List of dicts, one per optimization subproblem: `status` (`optimal`, `optimal (exact algorithm)`, `optimal (exact assignment)`, `optimal (dense)`, `optimal (maximum partial matching)`, `infeasible`, `infeasible (partial matching returned)`, `not certified`, `time limit`), `objective` (returned cost), `lower_bound` (a Lagrangian lower bound on the optimum of the complete problem, or `None` on branches that return no LP bound: the exact line algorithm and the exact slot assignment, whose `certificate` field says so), `duality_gap` (`objective - lower_bound`, always computed from the returned design after any tie-breaking, pruning or fallback; `NaN` when there is no bound), `assignment_residual` (unconstrained full matching: the primal-dual residual of the intermediate assignment on the candidate graph, not a bound on the returned design), `allowance` (constrained full matching: the gap below which the result is labelled optimal) and `flow_cap` (the most flow any feasible design sends across treated-control arcs), `primary_objective`, `n_required` and `n_matched` (pair matching), `min_reduced_cost`, `complementary_slackness_error` or `mip_gap`, `tolerance`, `rounds`, `graph_edges`, `tie_break`, `message`. When `lower_bound` is given, the returned cost exceeds the optimum by at most `duality_gap`. |
| `options` | Method-specific options used |
| `info`, `call`, `formula`, `estimand`, `method` | Descriptions of the call |

| Method | Meaning |
|---|---|
| `summary(interactions=False, addlvariables=None, standardize=True, data=None, pair_dist=True, un=True, improvement=False, subclass=False)` | Balance tables (`sum_all`, `sum_matched`, `nn`, ...) as R's `summary.matchit()`; `.plot()` draws a Love plot |
| `plot(type="qq", which_xs=None, ...)` | `"qq"`, `"ecdf"`, `"density"`, `"jitter"`, `"histogram"` |
| `match_data(drop_unmatched=True, ...)` | Matched data with `distance`, `weights`, `subclass` |
| `get_matches(...)` | One row per matched pair member (units used several times appear several times, with `id`) |
| `estimate_effect(outcome, ...)` | See below |

## `fm.estimate_effect(m, outcome, covariates=None, estimand=None, data=None, vcov="auto", cluster=None, interaction=True, conf_level=0.95)`

Weighted linear regression of the outcome on the treatment, the covariates and (by default)
their interactions in the matched sample, followed by g-computation over the target group of
the estimand. The estimate is `c' beta` with `c` the target-weighted mean of `X(1) - X(0)`;
the standard error is `sqrt(c' V c)`.

| Argument | Default | Meaning |
|---|---|---|
| `covariates` | formula right-hand side | List, formula string, or `False` for no adjustment |
| `estimand` | that of `m` | Target group: treated (ATT), controls (ATC) or all (ATE) |
| `data` | `m.match_data()` | For example `m.get_matches()` after matching with replacement |
| `vcov` | `"auto"` | `"auto"`: CR2 clustered on `subclass` with a t interval (Satterthwaite df) without replacement, two-way HC1 on `subclass` and `id` for `get_matches()` output, HC3 otherwise. `"CR2"`: as `clubSandwich::vcovCR(type = "CR2")` with `linear_contrast()` df. `"cluster"`: HC1 as `sandwich::vcovCL()` with a normal interval (the estimator of MatchIt's vignette). Also `"HC0"` to `"HC3"`, `"const"` |
| `cluster` | `"subclass"` | Cluster variable(s); several give multiway clustering |

**Returns** `EffectResult` with `estimate`, `std_error`, `statistic` (estimate over standard
error), `distribution` (`"t"` for CR2, `"normal"` otherwise), `df` (Satterthwaite df for CR2),
`p_value`, `conf_low`, `conf_high`, `coefficients` (DataFrame), `contrast` (the vector `c`),
`n_clusters`, `df_resid`, `notes`, `diagnostics` (for CR2: `cr2_lost_variance_share`, the
share of the contrast's variance carried by residual directions the design cannot observe,
under the identity working model named in `working_model`; `max_leverage`,
`smallest_cluster`, `df`) and `to_frame()` (columns `estimand`, `estimate`,
`std_error`, `statistic`, `distribution`, `df`, `p_value`, the interval and `n`).

**Errors and warnings.** `ValueError` for a contrast that is not estimable (a covariate
collinear with its interaction or with other columns in a way that leaves the effect
unidentified; the message names the columns), for a cluster variable with one cluster, no residual
degrees of freedom, or a treatment collinear with the covariates. Covariates are centered at their
weighted mean in the target group of the estimand (measured from an observed target unit, so a
covariate constant in the target group becomes exactly zero there) and scaled to unit maximum
magnitude before the fit, which makes the effect the coefficient of the treatment; estimability
is then judged in equilibrated coordinates (every weighted design column scaled to unit norm):
the effect is estimable exactly when the contrast is orthogonal to the null space of the
weighted design. In exact arithmetic the decision, the estimate, the standard error and the df
do not depend on the origin or nonzero scale of any covariate; in floating point they are
subject to the numerical tolerances of the rank and support tests. `coefficients` and `contrast` are reported for the original covariates. `UserWarning` (also stored in `notes`) for fewer than
20 clusters, leverage-one observations, CR2 degrees of freedom below 4, and a negative or zero
contrast variance. With CR2, when any part of the variance of the estimate (more than 1e-8 of it under the
identity working model, a numerical tolerance) comes from residuals that the regression fits
exactly within their subclass (for example a covariate cell with a single treated or control
unit), the variance of those observations is not identified, and the estimate is returned with
the standard error, test and interval set to `NaN` and an explanation; the same happens when
the Satterthwaite df are undefined or outside [1, min(G, n - k)] (there is no fallback to a normal
interval).

## Other functions

| Function | Meaning |
|---|---|
| `fm.match_data(m, ...)`, `fm.get_matches(m, ...)` | As the methods above |
| `fm.add_s_weights(m, s_weights)` | Attach sampling weights after matching |
| `fm.rbind_matchdata(*mds)` | Stack matched data sets with distinct subclasses |
| `fm.summary_matchit(m, ...)` | Same as `m.summary()` |
| `fm.mahalanobis_dist(X, treat=None)`, `fm.robust_mahalanobis_dist`, `fm.euclidean_dist`, `fm.scaled_euclidean_dist` | Distance matrices (N1 x N0 with `treat`, N x N without) |
| `fm.transform_covariates(X, method, treat=None)` | Covariates transformed so that Euclidean distance equals the chosen distance |
| `fm.load_lalonde()` | The LaLonde data of MatchIt |
| `fm.set_num_threads(n)`, `fm.get_num_threads()` | Threads for Numba kernels, KD-tree queries and scikit-learn models (`None` restores the default: `FASTMATCHIT_NUM_THREADS`, `NUMBA_NUM_THREADS`, `OMP_NUM_THREADS`, or all logical CPUs) |
| `fm.CertificationWarning` | Warning class for uncertified optimization results |

## Examples

Omitted units and a change of estimand:

```python
m = fm.matchit("treat ~ age + educ + race", data=d, caliper=0.1)
m.summary().nn            # "Unmatched" row: treated units without a match
# an effect estimated from m refers to the matched treated units only
```

Units used several times (matching with replacement):

```python
m = fm.matchit("treat ~ age + educ", data=d, replace=True, ratio=2)
gm = m.get_matches()      # a control used twice appears twice, with the same `id`
e = m.estimate_effect("re78", data=gm)   # clustered on subclass and id
```

Failure handling:

```python
import warnings
with warnings.catch_warnings():
    warnings.simplefilter("error", fm.CertificationWarning)   # stop on any uncertified result
    m = fm.matchit("treat ~ x1 + x2", data=d, method="full", distance="mahalanobis")
[r["status"] for r in m.solver_info]
```

## More examples

k:k coarsened exact matching (within each stratum, pairs are formed by distance and the
surplus units are dropped, so every stratum keeps equal numbers of treated and controls):

```python
m = fm.matchit(f, data=lalonde, method="cem", k2k=True)
m.summary(un=False).nn.loc[["Matched", "Unmatched"]]   # 50 treated and 50 controls matched
```

Subclassification with sparse subclasses: `min_n` moves units between neighboring subclasses
until each has at least `min_n` units of each group; with `subclass=20` on the LaLonde data
the smallest subclass has 10 units.

```python
m = fm.matchit(f, data=lalonde, method="subclass", subclass=20, min_n=2)
m.subclass.value_counts().min()
```

Limited reuse of controls: with replacement, `reuse_max=2` allows each control to be used at
most twice; the control weights then reflect the number of uses.

```python
m = fm.matchit(f, data=lalonde, method="nearest", replace=True, reuse_max=2)
gm = m.get_matches()                         # one row per use of a control
m.estimate_effect("re78", data=gm)           # two-way clustering on subclass and id
```

### Inference safeguards

Covariates are centered at an observed target unit first and then at the weighted mean of the
deviations in the target group, so a covariate that is constant in the target group is exactly
zero there. With exact arithmetic the estimability decision, estimate, standard error and df do
not depend on the origin or nonzero scale of a covariate; in floating point they are subject to
the numerical tolerances of the rank and support tests. The CR2 working model is identity.
`diagnostics["df_upper_bound"]` is min(number of clusters, residual degrees of freedom), an
upper bound on the rank of the quadratic form, so the df range check is a necessary check only.
`diagnostics["coefficient_lost_variance_shares"]` gives, for every reported coefficient in the
original parametrization, the working-model share of its variance carried by directions the
design cannot observe; a share above 1e-8 withholds that coefficient's standard error (with a
warning naming it). When inference on the effect is withheld, every CR2 coefficient standard
error is withheld as well, because a coefficient can be another presentation of the same
quantity. This is conservative: some coefficient standard errors that could be estimated are
then not reported. A point estimate without a standard error gives no interval or test.
