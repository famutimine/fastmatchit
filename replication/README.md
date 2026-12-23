# Replicating fastmatchit 0.1.11

Install this tree with python -m pip install . -r replication/requirements-replication.txt. Run python replication/replication.py --tables-only to verify the archived records and rebuild the tables. Run python replication/replication.py --parts 1 to check the illustration against example_output.txt. The separate journal archive additionally checks the manuscript source.

To rerun the statistical validation separately, use --parts 2 3 in a working copy. Additional measurements in parts 4 and 5 are optional. Figure 3 uses paired_grid.py. Table 6 uses the two Python grids.

## Optional short route with fresh measurements (about 30 minutes with R; R is optional for most checks)

From the folder that contains these files:

    python -m venv .venv
    .venv/bin/pip install . -r replication/requirements-replication.txt     # Windows: .venv\Scripts\pip
    .venv/bin/python replication/replication.py --quick

This runs Section 4 (exactly reproduced), the 250 comparisons with the stored R results
(Table 3), the solver, tie, thread, GLM and effect tests, and the speed comparison at 1,000 and
10,000 units (with R if `Rscript` is found, otherwise fastmatchit only), and writes everything
to `replication/output/`. The script stops with a nonzero exit code and a list of failures if
any check fails; there are no expected failures.

## Complete route

    .venv/bin/python replication/replication.py              # about 1.5 hours with R
    .venv/bin/python replication/replication.py --run-r      # also rebuild the R references

R 4.6.1 with MatchIt 4.8.2, optmatch 0.10.8, quickmatch 0.2.3, scclust 0.2.5, Matching
4.10-15, rgenoud 5.9-0.11, highs 1.15.1-2, sandwich 3.1-3, marginaleffects 1.0.0, clubSandwich
0.7.1 and jsonlite: `Rscript benchmark/install_r_packages.R` installs them, and
`Rscript benchmark/check_r_packages.R` prints each installed version next to the paper's and
exits with an error if a package is missing. The replication script runs this check before every
R step and fails if a package is missing (CRAN may install newer versions; the stored references
record the versions that produced them). The paper used R as distributed by CRAN,
with its reference BLAS; exact floating-point ties can be broken differently with other
builds (see `tests/validation/README.md`).

The R effect references (Section 5.3) are rebuilt with

    python tests/effect_export.py out/effect_inputs
    Rscript tests/effect_reference.R out/effect_inputs tests/fixtures/effect_reference.json

and genetic and cardinality matching (Table 4) with
`python tests/validation/stochastic.py out/stochastic path/to/Rscript`.

## Outputs

| Paper | File in `replication/output/` |
|---|---|
| Section 4 (code output) | `section4_output.txt` |
| Figures 1 and 2 | `figure1_love_plot.pdf`, `figure2_density.pdf` |
| Table 3 | `table3/validation_summary.csv`, case ledger `table3/validation_ledger.csv` |
| Table 4 | `table4/stochastic_python.csv` (and `stochastic_r.csv` with `--run-r`) |
| Table 5 (coverage) | `table5/coverage.csv` |
| Solver, tie, thread, GLM and effect checks | `part3_pytest_log.txt` |
| Optional timing subset through 100,000 units | `table6/results.md`, `table6/results.csv` |
| fastmatchit at the largest size | `table6_fastmatchit_n1000000.csv` (`n100000` with `--quick`) |
| Tables 3 through 10 from stored results (`--tables-only`) | LaTeX tables and `numbers.tex` in `tables/`, data exports including `table9_pylibs_per_process.csv`, `figure3_speed.pdf` |

Times depend on the computer.


## Additional verification

Run the Section 4 example with --parts 1. The alternative assignment exchanges the first two rows with the same score and treatment but different weights in lexicographic pair order. It verifies the full-matching objective to an absolute tolerance of 1e-10. No earlier design or package is needed.

Table 3 uses the Windows ledger. For the Linux check, install the same dependencies with Python 3.13.18 on Linux and run the validation ledger script on the same stored R fixtures.

    python tests/validation/ledger.py linux
    python tests/validation/tie_triplets.py linux_ties.csv linux/validation_ledger.csv
    Rscript tests/validation/r_ties.R linux_ties.csv linux/r_ties_linux.json

The second and third commands independently check the Linux triplets with R. The R check reported here used the Windows R installation and the corresponding local paths. Regenerate the triplets CSV on the machine running R, using the Linux ledger as input. The ledger uses the additional R check when the divergent triplet matches the supplemental fixture. See tests/validation/README.md for the decision replays and Cauchit tests. The resulting JSON is supplied in benchmark/results_paper/validation/linux. Row indices in these triplets are zero-based.

Use benchmark/REPRODUCE.md for the full grids and benchmark/head_to_head/README.md for Table 10. The reference outputs preserve each program's original timings. The article uses cross-package timing in Figure 3 and Table 10. Fresh timing runs do not overwrite these archived records.
