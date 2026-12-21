# fastmatchit usage guide

This guide walks through every feature of fastmatchit with runnable examples. All code uses the
Lalonde job-training data that ships with the package, so every block can be pasted into Python
as is. The test suite executes every code block in this file.

Contents

1. Installation
2. A first match
3. Reading the result
4. Checking balance: summary tables
5. Checking balance: plots
6. Estimating the treatment effect
7. Matching methods
8. Distance measures and propensity score models
9. Restrictions: exact, antiexact, calipers, Mahalanobis variables
10. Estimands, discarding, sampling weights
11. Large data
12. Translating R MatchIt code

---

## 1. Installation

```text
pip install fastmatchit
# or, in a uv project:
uv add fastmatchit
# or, with uv in any environment:
uv pip install fastmatchit
```

Requirements: Python 3.10 or later. Dependencies (numpy, scipy, pandas, numba, formulaic,
scikit-learn, matplotlib) install automatically. The first call in a new Python session compiles
the matching kernels; compiled code is cached on disk, so later sessions start fast.

## 2. A first match

```python
import fastmatchit as fm

lalonde = fm.load_lalonde()
lalonde.head()

m = fm.matchit(
    "treat ~ age + educ + race + married + nodegree + re74 + re75",
    data=lalonde,
    method="nearest",      # 1:1 nearest neighbor matching
    distance="glm",        # propensity score from logistic regression
)
print(m)
```

The formula names the treatment on the left and the covariates on the right, as in R. Categorical
columns (such as `race`) are expanded automatically. Transformations work inside the formula:

```python
m2 = fm.matchit(
    "treat ~ age + I(age^2) + educ + C(race) + married + np.log(re74 + 1)",
    data=lalonde,
)
```

As in R, `.` stands for every column of `data` except the treatment, and `- name` removes a
column. This uses every column except the outcome `re78`:

```python
m3 = fm.matchit("treat ~ . - re78", data=lalonde)
```

To remove several columns, write `- a - b - c` or, as in R, `- (a + b + c)`:

```python
m4 = fm.matchit("treat ~ . - (re75 + re78)", data=lalonde)
```

`m3.formula` shows the expanded formula.

## 3. Reading the result

```python
m.weights.head()          # matching weights (0 = not matched)
m.distance.head()         # propensity scores
m.subclass.head()         # matched pair / subclass membership
m.match_matrix.head()     # each treated unit and the control(s) it was matched to
m.discarded.sum()         # units dropped by `discard`
m.model                   # the fitted propensity score model
m.nn                      # sample sizes before and after matching
```

## 4. Checking balance: summary tables

`summary()` reproduces R MatchIt's balance statistics exactly: standardized mean differences
(SMD), variance ratios, empirical CDF statistics, standardized pair distances and sample sizes,
including the effective sample size.

```python
s = m.summary()
print(s)

s.sum_all          # balance before matching (pandas DataFrame)
s.sum_matched      # balance after matching
s.nn               # sample sizes

s = m.summary(improvement=True)     # percent balance improvement
s.reduction

s = m.summary(interactions=True)    # squares and two-way interactions
s = m.summary(addlvariables=["re74", "nodegree"])   # variables not used in matching
s = m.summary(standardize=False)    # raw mean differences and eQQ statistics
```

For subclassification, balance can also be shown within each subclass:

```python
ms = fm.matchit("treat ~ age + educ + race + married + nodegree + re74 + re75",
                data=lalonde, method="subclass", subclass=5)
print(ms.summary(subclass=True))
```

## 5. Checking balance: plots

All plot functions return matplotlib figures in a publication style (colorblind-safe colors).
Save them with `fig.savefig("name.png", dpi=300)` or as PDF.

How to read the Love plot: each row is a covariate. Hollow points are the standardized mean
differences (SMD) before matching ("All"), filled points after matching ("Matched"). The solid
vertical line at 0 is perfect balance. The dashed line marks the balance threshold, 0.1 by
default (a widely used rule of thumb: an absolute SMD below 0.1 indicates good balance), and the
shaded band is the region inside it. For variance ratios the solid line is at 1 and the dashed
lines at 0.5 and 2. The numbers behind the plot are in the `Std. Mean Diff.` column of
`summary()`.

```python
import matplotlib
matplotlib.use("Agg")       # not needed in Jupyter or an interactive session

s = m.summary()
fig = s.plot()                              # Love plot of absolute SMDs
fig = s.plot(var_order="unmatched")         # sorted by imbalance before matching
fig = s.plot(stat="var_ratio")              # variance ratios (log scale)
fig = s.plot(stat="ecdf_max", threshold=0.15)

fig = m.plot(type="overlap")                # mirrored propensity score distributions
fig = m.plot(type="jitter")                 # matched and unmatched units by propensity score
fig = m.plot(type="histogram")              # propensity score histograms, before and after

figs = m.plot(type="qq")                    # QQ plots (binary variables shown as proportions)
fig = m.plot(type="ecdf", which_xs=["age", "re74"])
fig = m.plot(type="density", which_xs=["age", "educ", "married"])
fig.savefig("balance_density.png", dpi=300)
```

With many covariates, `qq`, `ecdf` and `density` split the variables across pages
(`per_page=6` by default) and return a list of figures.

## 6. Estimating the treatment effect

`estimate_effect()` estimates the effect in the matched sample with no extra library. It follows
the approach recommended in R MatchIt's "Estimating Effects" vignette:

1. fit a weighted linear regression of the outcome on the treatment, the covariates and their
   interaction (the covariates default to those in the matching formula);
2. predict every unit's outcome under treatment and under control, and average the difference
   over the target group of the estimand (treated units for the ATT, control units for the ATC,
   all matched units for the ATE). This is g-computation;
3. compute robust standard errors: for matching without replacement, the bias-reduced
   cluster-robust estimator CR2 clustered on the matched pair or set (`subclass`), with a t
   interval on Satterthwaite degrees of freedom; HC3 otherwise.

A contrast that the data cannot identify (for example a covariate equal to its interaction with
the treatment in every matched row) is an error rather than an arbitrary number.

```python
eff = m.estimate_effect("re78")
eff
```

The result prints a table with the estimate, standard error, t (CR2) or z statistic, p-value
and 95% confidence interval. The same numbers are available as attributes or as a one-row DataFrame:

```python
eff.estimate, eff.std_error, eff.conf_low, eff.conf_high
eff.to_frame()
eff.coefficients.head()   # the fitted outcome regression
```

Common options:

```python
# Weighted difference in means, with no covariate adjustment
m.estimate_effect("re78", covariates=False).to_frame()

# Adjust for a chosen set of covariates (a formula right-hand side or a list of columns)
m.estimate_effect("re78", covariates="age + educ + re74 + re75").to_frame()

# Another standard error type and confidence level
m.estimate_effect("re78", vcov="HC3", conf_level=0.90).to_frame()
```

`vcov` accepts `"auto"` (default), `"CR2"`, `"cluster"`, `"HC0"`, `"HC1"`, `"HC2"`, `"HC3"`
and `"const"`. `"CR2"` matches `clubSandwich::vcovCR(fit, cluster = md$subclass, type = "CR2")`
with the degrees of freedom of `clubSandwich::linear_contrast()`. `"cluster"` uses the HC1
small-sample adjustment of `sandwich::vcovCL()`, the estimator in MatchIt's vignette, and accepts
several cluster variables with `cluster=`. In a coverage study on fixed full-matching designs
(benchmark/inference), HC1 intervals covered 75% to 92% of the time at the nominal 95% and CR2
intervals 95.5% to 99.4%, which is why CR2 is the default. CR2 has limits: when a subclass
is fitted exactly (for example the only treated or control unit in a covariate cell), the data
carry no information about the variance of those observations. If any part of the effect's
variance comes from them (beyond a numerical tolerance of 1e-8 of the total under the identity
working model), `estimate_effect()` withholds the standard error and interval with an
explanation. `result.diagnostics["cr2_lost_variance_share"]` gives that share under the
working model; it is not a bound on the share under heteroskedasticity, which can be much
larger. Satterthwaite df below 4 give a warning, and df outside the possible range [1, min(G, n - k)]
withhold inference as a numerical failure (min(G, n - k) is an upper bound on the rank of the
quadratic form, so this is a necessary check only). With CR2, a coefficient in
`result.coefficients` has no standard error when its own variance is partly carried by
directions the design cannot observe, and none of them has one when inference on the effect is
withheld. Covariates are centered at their weighted mean in the target group and scaled before
the fit, so shifting, rescaling or reversing the coding of a covariate does not change the
estimate, standard error, df or the estimability decision, up to the numerical tolerances of
the rank and support tests. With `vcov="cluster"`, estimates and
standard errors are identical to R's `lm()` with `sandwich` standard errors followed by
`marginaleffects::avg_comparisons()`. For R users, the equivalent R code is:

```text
fit <- lm(re78 ~ treat * (age + educ + race + married + nodegree + re74 + re75),
          data = md, weights = weights)
avg_comparisons(fit, variables = "treat", vcov = ~subclass,
                newdata = subset(md, treat == 1), wts = "weights")
```

`match_data()` returns the matched data itself (the original data restricted to matched units,
with `weights`, `distance` and `subclass` columns), for any other analysis:

```python
import numpy as np

md = m.match_data()
md[["treat", "re78", "weights", "subclass"]].head()

# Weighted difference in means (ATT), computed by hand
t = md["treat"] == 1
att = np.average(md.loc[t, "re78"], weights=md.loc[t, "weights"]) - \
      np.average(md.loc[~t, "re78"], weights=md.loc[~t, "weights"])
print(round(att, 1))
```

When matching with replacement, `get_matches()` gives one row per unit per match, so each pair
can be clustered correctly:

```python
mr = fm.matchit("treat ~ age + educ + race + married + nodegree + re74 + re75",
                data=lalonde, method="nearest", replace=True, ratio=2)
gm = mr.get_matches()
gm[["id", "subclass", "weights", "treat"]].head()
```

Passing this output to `estimate_effect()` clusters the standard errors on both the matched
set and the unit (`subclass` and `id`), as the MatchIt vignette advises for matching with
replacement:

```python
mr.estimate_effect("re78", data=gm).to_frame()
```

## 7. Matching methods

### Nearest neighbor (`method="nearest"`)

```python
f = "treat ~ age + educ + race + married + nodegree + re74 + re75"

fm.matchit(f, data=lalonde, method="nearest", ratio=3)                  # 3:1
fm.matchit(f, data=lalonde, method="nearest", replace=True)             # with replacement
fm.matchit(f, data=lalonde, method="nearest", reuse_max=2)              # each control used at most twice
fm.matchit(f, data=lalonde, method="nearest", ratio=2, max_controls=4)  # variable ratio
fm.matchit(f, data=lalonde, method="nearest", m_order="closest")        # closest pairs first
fm.matchit(f, data=lalonde, method="nearest", m_order="random", random_state=42)
```

`m_order` accepts `"largest"` (default for ATT), `"smallest"`, `"random"`, `"data"`,
`"closest"` and `"farthest"`.

### Optimal pair matching (`method="optimal"`)

Minimizes the total distance over all pairs. Solved exactly, including on a million units.

```python
mo = fm.matchit(f, data=lalonde, method="optimal", ratio=2)
mo2 = fm.matchit(f, data=lalonde, method="optimal", ratio=1.5, max_controls=3)  # variable ratio
```

### Optimal full matching (`method="full"`)

Every unit is placed in a subclass with at least one treated and one control unit. Supports
ATT, ATC and ATE.

```python
mf = fm.matchit(f, data=lalonde, method="full", estimand="ATE")
mf2 = fm.matchit(f, data=lalonde, method="full", min_controls=0.5, max_controls=3)
mf3 = fm.matchit(f, data=lalonde, method="full", caliper=0.1)
```

### Generalized full matching (`method="quick"`)

A fast approximation to full matching that scales to very large data.

```python
mq = fm.matchit(f, data=lalonde, method="quick")
```

### Genetic matching (`method="genetic"`)

A genetic algorithm finds covariate weights that optimize balance. `pop_size` and
`max_generations` control the search effort.

```python
mg = fm.matchit(f, data=lalonde, method="genetic", pop_size=30, max_generations=10,
                random_state=1, include_obj=True)
mg.obj     # weights found and balance achieved
```

### Coarsened exact matching (`method="cem"`)

```python
mc = fm.matchit(f, data=lalonde, method="cem")                       # Sturges bins
mc2 = fm.matchit(f, data=lalonde, method="cem",
                 cutpoints={"age": 4, "re74": "q4", "educ": [8, 12]},
                 grouping={"race": [["black"], ["hispan", "white"]]})
mc3 = fm.matchit(f, data=lalonde, method="cem", k2k=True, k2k_method="mahalanobis")
```

`cutpoints` accepts a number of bins, `"sturges"`, `"fd"`, `"scott"`, quantiles (`"q4"`) or
explicit cut values; `k2k=True` makes the strata 1:1.

### Exact matching (`method="exact"`)

```python
me = fm.matchit("treat ~ race + married + nodegree", data=lalonde, method="exact")
```

### Cardinality and profile matching (`method="cardinality"`)

Finds the largest matched sample whose covariate means are within `tols` standard deviations.

```python
mk = fm.matchit(f, data=lalonde, method="cardinality", tols=0.05)
mk2 = fm.matchit(f, data=lalonde, method="cardinality", ratio=float("nan"))   # profile matching
mk3 = fm.matchit(f, data=lalonde, method="cardinality", mahvars=["age", "educ", "re74"])
```

### Subclassification (`method="subclass"`)

```python
msub = fm.matchit(f, data=lalonde, method="subclass", subclass=6, estimand="ATE")
msub.q_cut       # propensity score cut points
```

### No matching (`method=None`)

Estimates the propensity score and applies `discard` only, which is useful for checking
initial imbalance:

```python
m0 = fm.matchit(f, data=lalonde, method=None)
print(m0.summary())
```

## 8. Distance measures and propensity score models

```python
fm.matchit(f, data=lalonde, distance="glm", link="probit")
fm.matchit(f, data=lalonde, distance="glm", link="linear.logit")   # match on the logit
fm.matchit(f, data=lalonde, distance="gbm", random_state=1)        # gradient boosting
fm.matchit(f, data=lalonde, distance="lasso", random_state=1)      # also "ridge", "elasticnet"
fm.matchit(f, data=lalonde, distance="randomforest", random_state=1)
fm.matchit(f, data=lalonde, distance="rpart")
fm.matchit(f, data=lalonde, distance="nnet", distance_options={"size": 4}, random_state=1)
fm.matchit(f, data=lalonde, distance="cbps")
fm.matchit("treat ~ s(age) + s(educ) + race + married + nodegree + re74 + re75",
           data=lalonde, distance="gam")
fm.matchit(f, data=lalonde, distance="bart", distance_options={"n_chains": 1}, random_state=1)
```

Covariate distances need no model:

```python
fm.matchit(f, data=lalonde, distance="mahalanobis")
fm.matchit(f, data=lalonde, distance="robust_mahalanobis")
fm.matchit(f, data=lalonde, distance="scaled_euclidean")
```

A vector of scores or a distance matrix can be supplied directly:

```python
import numpy as np

ps = fm.matchit(f, data=lalonde, method=None).distance.values
fm.matchit(f, data=lalonde, distance=ps)

X = lalonde[["age", "educ", "re74", "re75"]].values
D = fm.mahalanobis_dist(X, treat=lalonde["treat"].values)    # treated x control matrix
fm.matchit(f, data=lalonde, method="optimal", distance=D)
```

## 9. Restrictions: exact, antiexact, calipers, Mahalanobis variables

```python
fm.matchit(f, data=lalonde, exact=["race", "married"])          # match exactly on these
fm.matchit(f, data=lalonde, antiexact=["nodegree"], replace=True)  # must differ on these
fm.matchit(f, data=lalonde, caliper=0.2)                        # 0.2 SD of the propensity score
fm.matchit(f, data=lalonde, caliper={"": 0.2, "age": 5},        # "" is the propensity score
           std_caliper={"": True, "age": False})                # age caliper in years
fm.matchit(f, data=lalonde, mahvars=["age", "educ", "re74"],    # Mahalanobis within a
           caliper=0.25)                                         # propensity score caliper
```

## 10. Estimands, discarding, sampling weights

```python
fm.matchit(f, data=lalonde, estimand="ATC")
fm.matchit(f, data=lalonde, method="full", estimand="ATE")
fm.matchit(f, data=lalonde, discard="both", reestimate=True)     # common support

lalonde["sw"] = np.random.default_rng(1).uniform(0.5, 2, len(lalonde))
msw = fm.matchit(f, data=lalonde, s_weights="sw")
msw.match_data()["weights"].head()     # matching weights times sampling weights
```

## 11. Large data

fastmatchit is designed for millions of rows. A simulated example with 1,000,000 units:

```text
import numpy as np, pandas as pd, fastmatchit as fm
rng = np.random.default_rng(0)
n = 1_000_000
df = pd.DataFrame(rng.normal(size=(n, 6)), columns=[f"x{i}" for i in range(1, 7)])
df["treat"] = rng.binomial(1, 1 / (1 + np.exp(-(-1.3 + 0.6 * df.x1 - 0.3 * df.x6))))
m = fm.matchit("treat ~ x1 + x2 + x3 + x4 + x5 + x6", data=df, method="nearest")  # seconds
m = fm.matchit("treat ~ x1 + x2 + x3 + x4 + x5 + x6", data=df, method="optimal")  # seconds
```

Tips:

* Nearest neighbor, optimal pair, full, quick, CEM, exact and subclass matching all run in
  seconds at this size.
* Mahalanobis nearest neighbor matching uses KD-trees automatically for large problems
  (about a minute for a million units with 10 covariate columns). KD-trees work best with few
  covariates; with 20 or more, Mahalanobis matching on tens of millions of units can take hours,
  while propensity score methods still take minutes.
* For the lowest memory use with tens of millions of rows, write the formula as plain column
  names (`treat ~ x1 + x2 + cat`), store categorical variables as pandas `category` and binary
  variables as small integer types. Transformations such as `I(x1**2)` are supported but are
  built through formulaic, which makes extra copies of the data.
* Genetic matching runs one full match per candidate solution; reduce `pop_size` for big data.
* Cardinality matching solves an integer program; use `time=` to cap the solver time.
* Full matching with `min_controls`, `max_controls` or `omit_fraction` uses an LP solver and
  does not scale like the other methods (minutes at tens of thousands of units).
* Threads: `fm.set_num_threads(1)` (or the environment variable `FASTMATCHIT_NUM_THREADS=1`)
  limits every parallel part of fastmatchit (Numba kernels, KD-tree queries, scikit-learn
  models) to one thread; `fm.set_num_threads(None)` restores the default.

### Solver status and options

Optimal, full and cardinality matching report how each subproblem was solved:

```text
m = fm.matchit(f, data=lalonde, method="full")
m.solver_info[0]["status"]       # 'optimal', 'optimal (exact algorithm)',
                                 # 'optimal (exact assignment)', 'optimal (dense)',
                                 # 'optimal (maximum partial matching)', 'infeasible',
                                 # 'infeasible (partial matching returned)', 'not certified'
                                 # or 'time limit'
m.solver_info[0]["tolerance"]    # certificate tolerance (relative to the largest distance)
m.solver_info[0]["lower_bound"]  # Lagrangian lower bound on the optimum (None on exact
                                 # branches without an LP bound; see "certificate")
m.solver_info[0]["duality_gap"]  # objective - lower_bound: bound on the excess cost
```

A result that could not be certified optimal raises `fm.CertificationWarning`; to stop instead,
turn it into an error with `warnings.simplefilter("error", fm.CertificationWarning)`.
Misspelled options and method-specific options of other methods are errors
(`max_contorls=3` gives "Did you mean `max_controls`?"); general arguments a method does not
use are ignored with a warning, as in MatchIt; the options used are in `m.options`. When
antiexact restrictions or infinite distances make a complete optimal pair matching impossible,
the result is the largest possible matching of minimum cost, with the status
`'optimal (maximum partial matching)'` and a warning. The full list of options by method is
in the [reference manual](https://github.com/famutimine/fastmatchit/blob/main/docs/API.md).

## 12. Translating R MatchIt code

| R | Python |
|---|---|
| `matchit(treat ~ x1 + x2, data = d, method = "nearest")` | `fm.matchit("treat ~ x1 + x2", data=d, method="nearest")` |
| `exact = ~race` | `exact=["race"]` or `exact="~race"` |
| `caliper = c(.2, age = 5), std.caliper = c(TRUE, FALSE)` | `caliper={"": .2, "age": 5}, std_caliper={"": True, "age": False}` |
| `min.controls = 1, max.controls = 3` | `min_controls=1, max_controls=3` (dotted names are also accepted) |
| `distance.options = list(size = 4)` | `distance_options={"size": 4}` |
| `method = NULL` | `method=None` |
| `ratio = NA` (profile matching) | `ratio=float("nan")` |
| `summary(m, un = FALSE, improvement = TRUE)` | `m.summary(un=False, improvement=True)` |
| `plot(m, type = "jitter")` | `m.plot(type="jitter")` |
| `plot(summary(m))` | `m.summary().plot()` |
| `match.data(m)` | `m.match_data()` or `fm.match_data(m)` |
| `get_matches(m)` | `m.get_matches()` |
| `set.seed(1)` | `random_state=1` |
