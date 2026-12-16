# Replication materials

For the paper "fastmatchit: Fast and Scalable Matching for Causal Inference in Python".

## Contents

| Path | What it is |
|---|---|
| `replication/replication.py` | Reproduces Section 4, Table 2 and, with R installed, Table 3 and Figure 3 up to 100,000 units |
| `tests/` | The validation suite, with the stored R reference results (`tests/fixtures/`) |
| `benchmark/` | The full benchmark: scripts, instructions (`REPRODUCE.md`) and launchers |
| `benchmark/results_paper/` | The results reported in the paper, as produced by the benchmark scripts |
| `benchmark/plot_paper_figure.py` | Draws Figure 3 from `benchmark/results_paper/` |

## Software

Python 3.10 or later with `pip install fastmatchit==0.1.5` (or `pip install -e .` from this
folder). For the comparison with R: R 4.6.1 with MatchIt 4.8.2 and optmatch 0.10.8
(`Rscript benchmark/install_r_packages.R`). The paper used R as distributed by CRAN, with its
reference BLAS; exact ties can be broken differently with other BLAS libraries
(see `tests/validation/README.md`).

## Running

From the folder that contains this repository's files:

    pip install -e .
    python replication/replication.py            # about one hour on a 6-core desktop
    python replication/replication.py --quick    # smaller sizes, about ten minutes

Outputs are written to `replication/output/`:

| Paper | File |
|---|---|
| Section 4 (code output) | `section4_output.txt` |
| Figure 1 | `figure1_love_plot.pdf` |
| Figure 2 | `figure2_density.pdf` |
| Table 2 | `table2_validation_summary.csv` (details in `table2_validation.csv`) |
| Table 3 and Figure 3, up to 100,000 units | `table3_figure3_results.md`, `table3_figure3_speed.pdf` |
| Table 3, fastmatchit at 1,000,000 units | `table3_fastmatchit_one_million.csv` |

Section 4 and Table 2 are reproduced exactly. Times depend on the computer.

## The full benchmark

Table 3 at 500,000 and 1,000,000 units, the R runs with a three-hour limit, the start-up cost,
Table 4 (22 million units) and Table 5 (other Python packages) take several hours, mostly
waiting for R. `benchmark/REPRODUCE.md` gives the commands for Windows, macOS and Linux. The
results reported in the paper are in `benchmark/results_paper/`:

| Paper | Folder |
|---|---|
| Table 3, Figure 3 (one thread) | `main_1thread/` |
| Table 3, Figure 3 (12 threads) | `main_12threads/` |
| R runs with a three-hour limit | `r_rerun/` |
| Start-up cost (Section 6.2) | `cold_start/` |
| Table 4 | `big/` |
| Table 5 | `pylibs/` |

Each folder holds the results table (`.csv` and `.md`) and the software and hardware details
(`environment.json`). `python benchmark/plot_paper_figure.py` redraws Figure 3 from them.
