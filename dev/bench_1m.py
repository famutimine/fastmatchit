import sys, time, warnings, numpy as np
sys.path.insert(0, "tests")
warnings.simplefilter("ignore")
from simdata import simulate
import fastmatchit as fm
F = "treat ~ x1 + x2 + x3 + x4 + x5 + x6 + b1 + cat"
d0 = simulate(5000, 1)
for meth, kw in [("nearest", {}), ("nearest", dict(replace=True)), ("optimal", {}), ("full", {}), ("quick", {}), ("subclass", {}), ("cem", {})]:
    fm.matchit(F, data=d0, method=meth, **kw).summary()
n = int(sys.argv[1]) if len(sys.argv) > 1 else 1_000_000
which = sys.argv[2].split(",") if len(sys.argv) > 2 else None
d = simulate(n, 0)
print("n =", n, "treated =", d.treat.sum(), flush=True)
def run(label, formula=None, **kw):
    if which and label.split()[0] not in which: return
    t = time.time()
    m = fm.matchit(formula or F, data=d, **kw)
    t1 = time.time() - t
    t = time.time(); s = m.summary(); t2 = time.time() - t
    tab = s.sum_matched if s.sum_matched is not None else s.sum_all
    smd = np.nanmax(np.abs(tab.iloc[1:, 2].values))
    print(f"{label:34s} match={t1:7.2f}s summary={t2:5.2f}s matched={int((m.weights>0).sum()):8d} max|SMD|={smd:.3f}", flush=True)
run("ps glm only", method=None)
run("nearest 1:1", method="nearest")
run("nearest 1:1 caliper .1", method="nearest", caliper=0.1)
run("nearest 1:1 exact=cat", method="nearest", exact=["cat"])
run("nearest 2:1", method="nearest", ratio=2)
run("nearest 1:1 replace", method="nearest", replace=True)
run("nearest closest", method="nearest", m_order="closest")
run("nearest mahalanobis", method="nearest", distance="mahalanobis")
run("optimal 1:1", method="optimal")
run("full", method="full")
run("quick", method="quick")
run("subclass", method="subclass")
run("exact b1+cat", method="exact", formula="treat ~ b1 + cat")
run("cem", method="cem")
