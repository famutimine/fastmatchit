"""One fastmatchit run: python bench_py.py <csv> <method-key> <out.json> [repeats]

Times matchit() (or summary()) only; data loading is excluded. Numba kernels are
compiled on a small warm-up dataset first, so compile time is not counted.
"""
import json
import pathlib
import sys
import time
import warnings

import numpy as np
import pandas as pd

import fastmatchit as fm

warnings.simplefilter("ignore")
HERE = pathlib.Path(__file__).parent
spec = json.loads((HERE / "methods.json").read_text())
csv, key, out = sys.argv[1], sys.argv[2], sys.argv[3]
repeats = int(sys.argv[4]) if len(sys.argv) > 4 else 3
kw = dict(spec["methods"][key]["py"])
do_summary = kw.pop("_summary", False)

sys.path.insert(0, str(HERE))
from make_data import simulate  # noqa: E402

warm = simulate(3000, seed=1)
warm["cat"] = warm["cat"].astype("category")
fm.matchit(spec["formula"], data=warm, **kw).summary()

d = pd.read_csv(csv)
d["cat"] = d["cat"].astype("category")
times = []
for _ in range(repeats):
    t0 = time.perf_counter()
    m = fm.matchit(spec["formula"], data=d, **kw)
    el = time.perf_counter() - t0
    if do_summary:
        t0 = time.perf_counter()
        m.summary()
        el = time.perf_counter() - t0
    times.append(el)
res = dict(seconds=float(np.median(times)), all_seconds=times, n_matched=int((m.weights > 0).sum()),
           weights=m.weights.values.tolist())
if m.subclass is not None:
    res["subclass"] = np.where(m.subclass.isna(), -1, m.subclass.cat.codes + 1).tolist()
if m.distance is not None:
    res["distance"] = m.distance.values.tolist()
pathlib.Path(out).write_text(json.dumps(res))
