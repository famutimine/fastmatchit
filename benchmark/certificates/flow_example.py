"""Record of the dense constrained full-matching example quoted in Section 3.4.

Four treated units and four controls, a supplied distance matrix with zero diagonal and
off-diagonal entries of order 1e-9 except one entry of 1 (smallest positive entry 1e-9,
largest 1, ratio 1e9), and 0.5 to 2 controls per treated unit. The optimum is zero.
Writes the solver record to the JSON file given as the first argument; the manuscript
quantities are generated from that file by replication/make_tables.py, and
tests/test_bounds.py checks that the installed package reproduces it.
"""
import json
import sys

import numpy as np
import pandas as pd

import fastmatchit as fm

C = 1e-9 * np.array([[0, 8, 7, 1e9], [8, 0, 4, 5], [5, 3, 0, 8], [1, 8, 7, 0]])


def run():
    d = pd.DataFrame({"t": [1] * 4 + [0] * 4, "x": range(8)})
    m = fm.matchit("t ~ x", data=d, distance=C, method="full", min_controls=0.5,
                   max_controls=2)
    rec = dict(m.solver_info[0])
    pos = C[C > 0]
    rec["smallest_positive_distance"] = float(pos.min())
    rec["largest_distance"] = float(pos.max())
    rec["fastmatchit_version"] = fm.__version__
    return rec


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "flow_example.json"
    with open(out, "w", newline="\n") as f:
        json.dump(run(), f, indent=1, sort_keys=True)
        f.write("\n")
