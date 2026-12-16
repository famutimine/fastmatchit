# Reproducing the fastmatchit vs R MatchIt benchmark

Everything needed to repeat the comparison is in the `benchmark` folder of the
[fastmatchit repository](https://github.com/famutimine/fastmatchit).

## What the benchmark does

1. `benchmark/make_data.py` simulates datasets of 1,000 to 1,000,000 units with a fixed seed (2026):
   six normal covariates, one binary covariate, one four-level categorical covariate, and a
   logistic treatment assignment. The SHA-256 checksum of every CSV is written to
   `results/environment.json`, so anyone can confirm they used byte-identical data.
2. For each size and method (listed in `benchmark/methods.json`), the same formula and options are
   run in R MatchIt (`bench_r.R`) and fastmatchit (`bench_py.py`), each in its own process with a
   time limit (default 900 seconds).
3. Timing covers one `matchit()` call including propensity score estimation (the `summary` row times
   `summary()` alone). Data loading is excluded. fastmatchit times are the median of 3 runs after a
   warm-up that compiles the Numba kernels; R times are the median of 3 runs up to 100,000 units
   (`--r-repeats 3`) and a single run above. `--threads 1` limits BLAS, OpenMP and Numba to one
   thread in every run, as R's reference BLAS uses one thread; without it, fastmatchit uses all
   cores for its linear algebra and for matching with replacement.
   `cold_start.py` measures the start-up cost that the warm-up leaves out: `import fastmatchit`
   and the first `matchit()` call, with and without the Numba cache on disk.
4. Agreement between the two libraries is checked on every run:
   * methods that should match exactly (nearest neighbor variants, quick, subclass, cem, summary):
     the matching weights are compared unit by unit;
   * optimal and full matching: the total within-subclass propensity score distance is compared
     (optmatch rounds distances, so fastmatchit's exact solution is expected to be equal or lower).
5. When an R run fails at one size (time limit or out of memory), larger sizes of that method are
   not run in R, and the table says so.

## Requirements

* Python via [uv](https://docs.astral.sh/uv/) (the script creates its own `.venv` and installs the
  pinned versions in `benchmark/requirements-bench.txt`).
* R 4.4 or later. `benchmark/install_r_packages.R` tries MatchIt 4.8.2 and optmatch 0.10.8 and falls
  back to the current CRAN versions; the versions actually used are recorded in
  `results/environment.json` and `results/r_sessionInfo.txt`.

## Getting the kit

Clone the repository and run every command below from its root folder:

    git clone https://github.com/famutimine/fastmatchit
    cd fastmatchit

## Step 1: main comparison

Windows (PowerShell):

    powershell -ExecutionPolicy Bypass -File benchmark\windows\run_benchmark.ps1

macOS or Linux:

    uv venv .venv && uv pip install --python .venv/bin/python -e . -r benchmark/requirements-bench.txt
    Rscript benchmark/install_r_packages.R
    .venv/bin/python benchmark/run_benchmark.py

Options: `--sizes 1000 10000`, `--methods nearest optimal`, `--timeout 600`, `--repeats 5`, `--skip-r`,
`--threads 1`, `--results <folder>`, `--r-repeats 3`, `--reuse-r-from <folder>` with `--reuse-r-above <n>`.

The paper reports three runs of this step. For the first, the R runs above 100,000 units (one
run each) were taken from an earlier run of the same step with
`--reuse-r-from results --reuse-r-above 100000`; from scratch, the first command below runs them
too:

    .venv/bin/python benchmark/run_benchmark.py --threads 1 --results results_1thread --r-repeats 3
    .venv/bin/python benchmark/run_benchmark.py --results results_mt --reuse-r-from results_1thread --reuse-r-above 0 --skip-r
    .venv/bin/python benchmark/cold_start.py

## Step 2: large-scale test and R cells without the time limit

Run after step 1. Windows (PowerShell):

    powershell -ExecutionPolicy Bypass -File benchmark\windows\run_big_then_r_rerun.ps1

macOS or Linux:

    .venv/bin/python benchmark/big/run_big.py
    .venv/bin/python benchmark/rerun_r_timeouts.py --timeout 10800 --include-skipped

This does two things in order:

1. **fastmatchit only, 2,000,000 treated and 20,000,000 control units, 20 covariates**
   (16 continuous, 2 binary, 2 categorical): `benchmark/big/run_big.py`. The data are generated in
   memory from a fixed seed (no CSV); the SHA-256 checksum of the generated data is recorded for
   every run. Each method runs once in its own process with a 1-hour limit, and peak memory is
   recorded. Results: `benchmark/big/results_big/`. R is not run at this size.
2. **R cells that hit the 15-minute limit in step 1**, rerun once each with a 3-hour limit, together
   with larger sizes of the same method that were skipped because of the limit:
   `benchmark/rerun_r_timeouts.py`. Results: `benchmark/results/r_rerun.md` and `r_rerun.csv`.

## Step 3: other Python matching libraries

Compares fastmatchit with pymatchit-causal, cohortmatch, psmpy, pysmatch and causalml on the same
data, in a separate environment (`.venv-pylibs`). Windows (PowerShell):

    powershell -ExecutionPolicy Bypass -File benchmark\windows\run_pylibs.ps1

macOS or Linux:

    uv venv .venv-pylibs && uv pip install --python .venv-pylibs/bin/python -e . -r benchmark/pylibs/requirements-pylibs.txt
    .venv-pylibs/bin/python -m ensurepip && .venv-pylibs/bin/python -m pip install pysmatch==2.3.0
    .venv-pylibs/bin/python benchmark/pylibs/run_pylibs.py

pysmatch is installed with pip because its wheel contains a duplicated file that uv refuses.

Results: `benchmark/pylibs/results_pylibs/`.

## Independent check of full matching optimality

    cd benchmark
    python verify_full_optimum.py 10000

solves the same full matching problem with scipy's assignment solver (independent of fastmatchit
and optmatch) and prints the exact minimum total distance next to the totals found by fastmatchit
and R MatchIt.

## Outputs (`benchmark/results/`)

| File | Content |
|---|---|
| `results.md` | Table of times, speedups and agreement checks |
| `results.csv` | The same data, machine readable |
| `speed.png` | Time versus number of units for both libraries |
| `environment.json` | CPU, cores, RAM, OS, software versions, data checksums, command used |
| `python_packages.txt` | Exact Python package versions |
| `r_sessionInfo.txt` | R `sessionInfo()` |
| `raw/` | Per-run JSON output (timings, weights, subclasses) for independent checking |
| `r_rerun.md`, `r_rerun.csv` | R cells rerun without the 15-minute limit (step 2) |

Absolute times depend on hardware; the agreement checks and the data checksums do not.
