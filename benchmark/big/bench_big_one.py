"""One fastmatchit run on the large data: python bench_big_one.py <method> <n_treated> <n_control> <out.json>"""
import json
import pathlib
import sys
import time
import warnings

import numpy as np

warnings.simplefilter("ignore")
HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE))
from big_data import FORMULA, checksum, simulate_big  # noqa: E402

import fastmatchit as fm  # noqa: E402

METHODS = {
    "nearest": dict(method="nearest"),
    "nearest_caliper": dict(method="nearest", caliper=0.1),
    "nearest_ratio2": dict(method="nearest", ratio=2),
    "nearest_replace": dict(method="nearest", replace=True),
    "nearest_exact": dict(method="nearest", exact=["cat1"]),
    "nearest_mahal": dict(method="nearest", distance="mahalanobis"),
    "optimal": dict(method="optimal"),
    "full": dict(method="full"),
    "quick": dict(method="quick"),
    "subclass": dict(method="subclass"),
    "exact": dict(method="exact", _formula="treat ~ b1 + b2 + cat1 + cat2"),
    "cem": dict(method="cem", cutpoints=4),
    "summary": dict(method="nearest", _summary=True),
    "estimate_effect": dict(method="nearest", _effect=True),
}


def peak_mb():
    try:
        import psutil
        mi = psutil.Process().memory_info()
        v = getattr(mi, "peak_wset", None)          # Windows
        if v:
            return v / 2**20
    except Exception:
        pass
    try:
        import resource
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024   # Linux: KB
    except Exception:
        return float("nan")


key, nt, nc, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
kw = dict(METHODS[key])
formula = kw.pop("_formula", FORMULA)
do_summary = kw.pop("_summary", False)
do_effect = kw.pop("_effect", False)

# compile numba kernels on small data first (not timed)
warm = simulate_big(3000, 30000, seed=1)
fm.matchit(formula, data=warm, **kw)

t0 = time.perf_counter()
d = simulate_big(nt, nc)
gen_s = time.perf_counter() - t0
mem_data = peak_mb()

t0 = time.perf_counter()
m = fm.matchit(formula, data=d, **kw)
match_s = time.perf_counter() - t0
extra_s = None
if do_summary:
    t0 = time.perf_counter()
    m.summary()
    extra_s = time.perf_counter() - t0
if do_effect:
    t0 = time.perf_counter()
    e = m.estimate_effect("y")
    extra_s = time.perf_counter() - t0
res = dict(method=key, n_treated=nt, n_control=nc, generate_seconds=gen_s, match_seconds=match_s,
           extra_seconds=extra_s, n_matched=int((m.weights > 0).sum()),
           n_matched_treated=int(((m.weights > 0) & (m.treat == 1)).sum()),
           peak_memory_mb=peak_mb(), data_memory_mb=mem_data, data_sha256=checksum(d))
if do_effect:
    res.update(effect=e.estimate, effect_se=e.std_error)
pathlib.Path(out).write_text(json.dumps(res, indent=1))
print(json.dumps(res))
