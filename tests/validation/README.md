# Validation against R MatchIt

`tests/test_validation.py` compares fastmatchit with R MatchIt on 5 datasets and 46 matching
configurations each (230 comparisons). The R results are stored in
`tests/fixtures/r_validation.json.gz`, so the tests run without R. To rebuild them with the R
installed on your machine:

    python tests/validation/make_reference.py path/to/Rscript

The datasets (`tests/fixtures/data/`):

| Dataset | Units | Source |
|---|---|---|
| lalonde | 614 | MatchIt (Dehejia and Wahba subset with PSID controls) |
| lalonde_dw | 445 | Matching (the experimental sample) |
| nuclearplants | 32 | optmatch |
| ggi | 10,829 | Matching (Gerber, Green and Imai get-out-the-vote data, 29-level factor) |
| sim | 3,000 | simulated (seed 2026) |

Each dataset has a column `sw` of random sampling weights for the `s_weights` checks.

## Criteria

* **Identical** (most configurations): the matching weights agree to 1e-8 and every entry of
  the balance table from `summary()` agrees to 1e-6.
* **Optimal and full matching**: optmatch rounds distances internally (its `tol` argument), so
  the R match is not always exactly optimal. The test requires the same number of matched units
  and a total within-subclass distance no larger than R's.
* **Errors**: where R stops with an error (for example no matches in the 32-unit data), fastmatchit
  must stop with an error too.

## Known differences

Two kinds of difference remain, both listed in `TIE_SENSITIVE` and `ALT_OPTIMUM` in the test.

**Exact ties.** When several controls are equally close to a treated unit (the same propensity
score, or the same Mahalanobis distance), any of them is a valid nearest neighbor. R and
fastmatchit use the same tie rule, but whether two scores are equal, or differ in the last
binary digit, depends on floating point rounding in the propensity score model; for
`method = "quick"` the order also depends on scclust's kd-tree search. With data that have many
identical covariate patterns these configurations differ in a few units. The test then requires
an equivalent match: at most 10% of units with different weights and the largest absolute
standardized mean difference within 0.03 of R's.

Against the stored references (CRAN R 4.6.1, MatchIt 4.8.2, R's default BLAS), on Linux:

| Dataset | Configuration | Units with different weights |
|---|---|---|
| lalonde | quick (ATT, ATE) | 4 and 6 of 614 |
| lalonde_dw | nearest with `mahvars` and caliper | 2 of 445 |
| lalonde_dw | quick (ATT, ATE) | 16 and 30 of 445 |
| ggi | nearest with `mahvars` and caliper | 4 of 10,829 |
| ggi | quick (ATT, ATE) | 512 and 605 of 10,829 |
| ggi | cem with `k2k` | 4 of 10,829 |

All other configurations give identical weights and balance tables on this platform.


The same equivalence check is applied on every dataset to nearest neighbor matching with
Mahalanobis, robust Mahalanobis, Euclidean or scaled Euclidean distance, with `mahvars`, and to
`cem` with `k2k`. Two pairs at the same distance in exact arithmetic (frequent with discrete
covariates) can differ in the last binary digit, and the direction depends on the platform's
floating point library, so the match is identical to R on some platforms and differs in a few
units on others.

**Several optimal solutions.** With `max_controls`, optmatch first solves an intermediate full
match without the maximum and keeps as many controls as it can within the maximum
(`fullmatch_try_recovery`). That intermediate problem has many equally good solutions, so the
number of controls kept depends on which one the solver returns: on the GGI data R keeps 576
controls and fastmatchit 701. Both are valid full matches; the test checks that every subclass
has one treated unit and between 1 and `max_controls` controls.

## Note on BLAS

R's linear algebra library affects the last digits of the propensity score. R as installed from
CRAN uses R's reference BLAS, where units with the same covariates get identical scores; R linked
to OpenBLAS (as in some conda builds) can give them scores that differ in the last digit, which
changes how ties are broken. The stored references are built with CRAN R and its default BLAS.
