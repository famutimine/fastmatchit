# Validation against R MatchIt

`tests/test_validation.py` compares fastmatchit with R MatchIt on 5 datasets and 50 matching
configurations each (250 comparisons). The R results (weights, match matrices, subclasses,
scores, matched counts and balance tables) are stored in `tests/fixtures/r_validation.json.gz`,
so the tests run without R. To rebuild them with the R installed on your machine:

    python tests/validation/make_reference.py path/to/Rscript

The stored references were built with R 4.6.1 (CRAN, reference BLAS), MatchIt 4.8.2,
optmatch 0.10.8, quickmatch 0.2.3 and scclust 0.2.5; the versions are stored in the file
(`_versions`).

The datasets (`tests/fixtures/data/`, licenses in `docs/PROVENANCE.md`):

| Dataset | Units | Source |
|---|---|---|
| lalonde | 614 | MatchIt (Dehejia and Wahba subsample, PSID controls) |
| lalonde_dw | 445 | Matching (the experimental sample) |
| nuclearplants | 32 | optmatch |
| ggi | 10,829 | Matching (Gerber, Green and Imai get-out-the-vote data, 29-level factor) |
| sim | 3,000 | simulated (seed 2026) |

Each dataset has a column `sw` of random sampling weights for the `s_weights` checks; the
column `uid` (consecutive rows share an id) is added at load time for `unit_id`.

## The case ledger

`tests/validation/ledger.py` places every comparison in one category:

| Category | Meaning |
|---|---|
| identical | weights to 1e-8, the same pairs (nearest neighbor) or the same subclasses up to relabeling, every balance statistic to 1e-6, the same counts |
| equal weights, other pairs | identical weights and balance statistics, different pairs or subclasses |
| tie at first divergence | nearest neighbor: following the matching order, the first focal unit whose matches differ has two candidates at equal distance (within 1e-9 of the scale) under both packages' distances |
| lower / equal total distance | optimal and full matching: the same matched counts and a total within-subclass distance (on unrounded scores) lower than or equal to R's |
| different retention | different numbers of retained units |
| error, same reason | both packages stop, with the same message |
| unresolved | any other difference |
| (failures) | higher total distance than R; an error in only one package or for a different reason |

    python tests/validation/ledger.py OUTDIR

writes `validation_ledger.csv` (one row per comparison: units differing by group, matched
counts, effective sample sizes, balance differences, score differences, totals and the
first-divergence trace), `validation_summary.csv` and `validation_environment.json`.

The test suite fails on any failure category, requires every nearest neighbor comparison to be
identical, equal-weight, a verified tie or a matching error, and bounds the documented
unresolved cases:

| Dataset | Configuration | Category | Units differing |
|---|---|---|---|
| lalonde, lalonde_dw, ggi | quick (ATT and ATE) | unresolved: scclust's kd-tree order on tied neighbors | 4 to 30; 512 and 605 of 10,829 on ggi |
| ggi | cem with `k2k` | unresolved: pairing within strata | 8 (Windows) or 4 (Linux) of 10,829 |
| ggi | nearest, `link = "cauchit"` | unresolved: scores differ by up to 2.8e-6 | 4 of 10,829 |
| ggi | full, `max_controls = 3` | different retention (R 576, fastmatchit 598 controls) | |

Exact ties in floating point are platform dependent: on Windows 11 (reference environment)
181 comparisons are identical, on Linux 184. The three differences are verified ties or
equal-weight cases.

Genetic and cardinality matching are compared as distributions over seeds and tolerances by
`tests/validation/stochastic.py` (with R if available).
