"""Draw Figure 3 of the paper (speed by number of units) from the stored results.

Usage (from the repository root):  python benchmark/plot_paper_figure.py [results folder]
Reads benchmark/results_paper/ by default and writes figure3_speed.pdf and .png there.
To draw it from a new run, pass the folder that holds main_1thread/, main_12threads/ and
r_rerun/ in the same layout.
"""
import pathlib
import sys

import pandas as pd

HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE))
from plot_speed import plot_speed  # noqa: E402

base = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "results_paper"
one = pd.read_csv(base / "main_1thread" / "results.csv")
many = pd.read_csv(base / "main_12threads" / "results.csv")
rerun = pd.read_csv(base / "r_rerun" / "r_rerun.csv")
plot_speed(one, rerun, path_png=base / "figure3_speed.png", path_pdf=base / "figure3_speed.pdf",
           ncol=3, width=6.1, row_height=1.75, extra=many,
           labels=("fastmatchit, 1 thread", "fastmatchit, 12 threads"))
print("Wrote", base / "figure3_speed.pdf")
