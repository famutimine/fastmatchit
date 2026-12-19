"""One fastmatchit process: python bench_py.py <csv> <method-key> <out.json> [steady]

Protocol (the same as bench_r.R):
  1. import the package and read the data (import time recorded, data loading excluded);
  2. "first call": one timed matchit() call on the benchmark data in this fresh process
     (includes any lazy initialization, e.g. loading cached Numba kernels);
  3. "steady state": `steady` further timed calls in the same process.
Calls shorter than 0.1 s are timed in batches (repeated until 0.5 s, at most 50 calls) and
reported as the mean per call. Wall and CPU (user + system) times are both recorded; their
ratio shows how many cores a call used. Before each timed call the start time is written to
<out.json>.progress, so a driver that stops the process can tell how long the call ran.
"""
import json
import os
import pathlib
import sys
import time

t_import = time.perf_counter()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import warnings  # noqa: E402

import fastmatchit as fm  # noqa: E402
import_seconds = time.perf_counter() - t_import

warnings.simplefilter("ignore")
HERE = pathlib.Path(__file__).parent
spec = json.loads((HERE / "methods.json").read_text())
csv, key, out = sys.argv[1], sys.argv[2], sys.argv[3]
steady = int(sys.argv[4]) if len(sys.argv) > 4 else 2
kw = dict(spec["methods"][key]["py"])
do_summary = kw.pop("_summary", False)
formula = kw.pop("_formula", spec["formula"])
progress = pathlib.Path(out + ".progress")

d = pd.read_csv(csv)
d["cat"] = d["cat"].astype("category")
if do_summary:
    m0 = fm.matchit(formula, data=d, **kw)       # untimed: the summary row times summary()


def once():
    progress.write_text(json.dumps(dict(call_start=time.time())))
    c0, t0 = time.process_time(), time.perf_counter()
    m = m0.summary() if do_summary else fm.matchit(formula, data=d, **kw)
    return m, time.perf_counter() - t0, time.process_time() - c0


def timed():
    m, wall, cpu = once()
    if wall >= 0.1:
        return m, wall, cpu, 1
    b = int(min(50, max(2, np.ceil(0.5 / max(wall, 1e-4)))))
    tw = tc = 0.0
    for _ in range(b):
        m, w_, c_ = once()
        tw += w_
        tc += c_
    return m, tw / b, tc / b, b


m, first, first_cpu = once()                     # first call: never batched
st, st_cpu, st_b = [], [], []
for _ in range(steady):
    m, w_, c_, b = timed()
    st.append(w_)
    st_cpu.append(c_)
    st_b.append(b)
if do_summary:
    m = m0
res = dict(first_seconds=first, first_cpu=first_cpu, steady_seconds=st, steady_cpu=st_cpu,
           steady_batch=st_b, import_seconds=import_seconds,
           threads=fm.get_num_threads(), n_matched=int((m.weights > 0).sum()),
           weights=m.weights.values.tolist(), pid=os.getpid())
if m.subclass is not None:
    res["subclass"] = np.where(m.subclass.isna(), -1, m.subclass.cat.codes + 1).tolist()
if m.distance is not None:
    res["distance"] = m.distance.values.tolist()
if getattr(m, "solver_info", None):
    res["solver_info"] = [{k: (v if isinstance(v, (str, int, float)) or v is None else float(v))
                           for k, v in r.items()} for r in m.solver_info]
pathlib.Path(out).write_text(json.dumps(res))
