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
| replayed tie | both partitions and weights reconstructed from tied decisions, or both greedy paths checked against every eligible candidate within 1e-12 of the minimum |
| unresolved | any other difference |
| (failures) | higher total distance than R; an error in only one package or for a different reason |

    python tests/validation/ledger.py OUTDIR

writes `validation_ledger.csv` (one row per comparison: units differing by group, matched
counts, effective sample sizes, balance differences, score differences, totals and the
first-divergence trace), `validation_summary.csv` and `validation_environment.json`.

The Windows and Linux ledgers contain 182 and 184 identical comparisons respectively. Neither ledger has unclassified differences. Other machines can break ties differently. One full match with max_controls=3 retains 598 controls in Python and 576 in R.

## Reproducing the decision checks

Use a working copy. After rebuilding the references, run the following from the root with Rscript on PATH and distances 0.1.13 installed in addition to the versions above.

    python tests/validation/replay.py Rscript
    python -m pytest tests/test_replay.py tests/test_validation.py
    python tests/validation/ledger.py OUTDIR

The first command rebuilds tests/fixtures/tie_replay.npz. The R script reconstructs the neighbor searches with the candidate order of scclust 0.2.5. These are reconstructed decisions, not logs from the C library. The replay checks all nearest distances on the shared R scores, the resulting partitions against the two native fits and the weights by subclass counts for both ATT and ATE. On lalonde, lalonde_dw and ggi there are 18, 44 and 2123 changed neighbors and then 2, 1 and 0 tied seed attachments on the reconstructed graph. The same three partitions are used for both estimands.

For ggi k:k CEM, focal_rows lists one-based treated positions where the pair changes. max_regret measures the largest distance above the available minimum over both greedy paths under both coordinate systems, including both alternatives at changed rows. Outcome contrasts in the ledger are differences in weighted group means for re78 or voted98. They diagnose sensitivity without using outcomes to choose a match.

The ggi Cauchit fit is separated. Numerical convergence does not establish a finite maximum likelihood estimate. The crossed-score test checks pairs in both directions. For the additional 40 synthetic fits run the following from tests/validation. The script writes stress.csv, with two Python routes per R fit.

    python stress.py Rscript

Genetic and cardinality checks are in tests/validation/stochastic.py.
