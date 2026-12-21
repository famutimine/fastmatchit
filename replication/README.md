# Replication materials

For the paper "fastmatchit: Fast and Scalable Matching for Causal Inference in Python"
(reference measurements from fastmatchit 0.1.9).

The archived tables and timings retain their original version. Use the v0.1.9 tag to
reconstruct the historical environment. Installing from this checkout runs the examples and
new measurements with the current code. The `--tables-only` option reads the archived data.
The quick route uses stored R validation references and runs the live R speed comparison
when Rscript is available. Use `--run-r` to regenerate the R validation references.

## Contents

| Path | What it is |
|---|---|
| `replication/replication.py` | Reproduces Section 4, Tables 3 to 5, the solver and effect checks, and Table 6 and Figure 3 up to 100,000 units; `--tables-only` rebuilds all tables, the numbers quoted in the text and Figure 3 from the stored results |
| `replication/requirements-replication.txt` | The pinned reference environment (Python 3.12.9 on Windows; the Linux runs used Python 3.13.18 with the same packages). This is the file to install; the `uv pip freeze` lists in `benchmark/results_paper/environments` and `acceptance` are provenance and contain local file references |
| `replication/tables/` | The generated tables, macros and data files included by the manuscript; `--tables-only` and `tests/test_tables.py` regenerate them and require identical files |
| `tests/` | The test suite, with the stored R reference results (`tests/fixtures/`) and the scripts that build them (`tests/validation/make_reference.py`, `tests/effect_reference.R`) |
| `tests/validation/ledger.py` | The case ledger of the comparison with R (Table 3) |
| `tests/validation/stochastic.py` | Genetic and cardinality matching over seeds and tolerances (Table 4) |
| `benchmark/` | The full benchmark: scripts, instructions (`REPRODUCE.md`) and Windows launchers |
| `benchmark/results_paper/` | Every result reported in the paper, with raw statuses, data checksums and the environment of each run |
| `docs/` | Usage guide, reference manual (`API.md`) and provenance of translated code and data (`PROVENANCE.md`) |

## Short route (about 30 minutes with R; R is optional for most checks)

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
| Table 6 and Figure 3, up to 100,000 units | `table6/results.md`, `table6/results.csv` |
| fastmatchit at the largest size | `table6_fastmatchit_n1000000.csv` (`n100000` with `--quick`) |
| All tables from stored results (`--tables-only`) | LaTeX tables and `numbers.tex` in `tables/`, 14 data exports including `table9_pylibs_per_process.csv`, `figure3_speed.pdf` |

Times depend on the computer.

## The full benchmark

Table 6 at 500,000 and 1,000,000 units, the R runs with a three-hour limit, the start-up cost,
Table 7 (22 million units), Table 8 (data regimes) and Table 9 (other Python packages) take
several hours, mostly waiting for R. `benchmark/REPRODUCE.md` gives the commands. The results
reported in the paper are in `benchmark/results_paper/`:

| Paper | Folder |
|---|---|
| Table 6, Figure 3 (one thread) | `main_1thread/` |
| Table 6 (all logical CPUs) | `main_mt/` |
| R Mahalanobis runs with a three-hour limit | `r_rerun/` |
| Start-up cost | `cold_start/` |
| Table 7 (22 million units; the `estimate_effect` row uses CR2) | `big/` |
| Table 8 (data regimes) | `regimes/` |
| Table 9 (other Python packages) | `pylibs/` |
| Table 3 (Windows and Linux ledgers) | `validation/` |
| Table 4 | `stochastic/` |
| Table 5 (coverage of effect intervals) | `inference/` |
| Effect references | `effect/` |

For fastmatchit 0.1.9, resolve `raw/` paths in the `stderr_file` column of
`pylibs/per_process.csv` inside `pylibs/fastmatchit_stderr_0.1.9.tgz`. Older archive-qualified
paths name the archive before the colon. Empty fields represent unavailable metadata.

The stored results are organized as follows.

| Folder | Preserved |
|---|---|
| `validation/`, `stochastic/` | Case ledgers and every per-run record, with environments |
| `main_1thread/`, `main_mt/`, `r_rerun/` | Every process's first and steady times and statuses, environments; error output of failed workers |
| `pylibs/` | Results, one record per attempt (`per_process.csv`: status, exit code where recorded, error file, times, run metadata and SHA-256 of each process's weights, and of every timed call for the latest fastmatchit and match-stream runs), error output (`pylibs_stderr.tgz`, `match_stream_stderr_0.1.8.tgz`, `fastmatchit_stderr_0.1.9.tgz`), environment with the list of runs; the earlier match-stream run in `superseded_match_stream_run/`; the raw weight files (95 MB) are not included |
| `big/`, `regimes/`, `cold_start/` | One record per run with timing, memory and solver statuses; `big/environment.json` gives the large-run environment. See the corresponding speed-run environments for the other studies |
| `inference/` | Every scenario with design, noise model, seed, exact SD, mean and RMS SE, expected CR2 SE, unestimated share, df, coverage counts and Monte Carlo intervals |
| `acceptance/0.1.7`, `acceptance/0.1.8`, `acceptance/0.1.9` | For each version: the referee's acceptance script results (for 0.1.9 also the fifth-round script and the 160 coefficient comparisons) from the source and wheel installations, the R preflight, the Windows test logs, the quick replication and tables-only logs and the environment freezes |
| `certificates/` | The solver record of the constrained full matching example quoted in Section 3.4 |
In `main_1thread/results.csv`, the column `r_source` marks the R cells reused from the earlier
single-call run above 100,000 units. `python benchmark/plot_paper_figure.py` redraws Figure 3.
