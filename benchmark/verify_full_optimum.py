"""Independent check of full matching optimality with scipy.

Usage (from the benchmark folder, after run_benchmark.py):
    python verify_full_optimum.py 10000

Computes the exact minimum total distance for full matching on the benchmark data with
scipy's linear_sum_assignment (a solver independent of fastmatchit and optmatch), using
the reduction of a minimum-weight edge cover to an assignment problem, and compares it
with the total within-subclass treated-control distance of the fastmatchit and R results.
"""
import json
import sys
import time

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

n = sys.argv[1] if len(sys.argv) > 1 else "10000"
t = pd.read_csv(f"data_v2/sim_{n}.csv")["treat"].to_numpy()
py = json.load(open(f"results/raw/py_full_{n}.json"))
r = json.load(open(f"results/raw/r_full_{n}.json"))
x = np.array(py["distance"], float)


def cost(o):
    s = np.array(o["subclass"], float)
    tot = 0.0
    for k in np.unique(s):
        i = s == k
        tot += np.abs(x[i & (t == 1)][:, None] - x[i & (t == 0)][None, :]).sum()
    return tot


T, C = np.where(t == 1)[0], np.where(t == 0)[0]
D = np.abs(x[T][:, None] - x[C][None, :])
mt, mc = D.min(1), D.min(0)
A = np.minimum(D - mt[:, None] - mc[None, :], 0.0)
if len(T) > len(C):
    A = A.T
t0 = time.time()
ri, ci = linear_sum_assignment(A)
opt = mt.sum() + mc.sum() + A[ri, ci].sum()
print(f"n = {n}: {len(T)} treated, {len(C)} control (scipy solve {time.time() - t0:.1f} s)")
print(f"exact optimum (scipy)     = {opt:.6f}")
print(f"fastmatchit total distance = {cost(py):.6f}")
print(f"R MatchIt total distance   = {cost(r):.6f}")
