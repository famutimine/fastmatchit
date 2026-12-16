import sys, warnings, time, numpy as np
sys.path.insert(0, "tests")
from rharness import run_r
import fastmatchit as fm
warnings.simplefilter("ignore")
d = fm.load_lalonde()
F = "treat ~ age + educ + race + married + nodegree + re74 + re75"
def same_partition(a, b):
    if ((a < 0) != (b < 0)).any(): return False
    m = a >= 0
    pairs = set(zip(a[m], b[m]))
    return len(pairs) == len(set(a[m])) == len(set(b[m]))
for name, kw, rargs in [("quick", {}, ""), ("quick_ate", dict(estimand="ATE"), "estimand = 'ATE'"),
                        ("quick_cal", dict(caliper=0.05), "caliper = .05"),
                        ("quick_exact", dict(exact=["married"]), "exact = ~married"),
                        ("quick_mahal", dict(distance="mahalanobis"), "distance = 'mahalanobis'"),
                        ("quick_disc", dict(discard="both"), "discard = 'both'")]:
    t0 = time.time(); m = fm.matchit(F, data=d, method="quick", **kw); tp = time.time() - t0
    r = run_r(f"matchit({F}, data = d, method = 'quick'{', ' + rargs if rargs else ''})")
    a = np.asarray(m.subclass.cat.codes); b = np.nan_to_num(r["subclass"] - 1, nan=-1).astype(int)
    s = m.summary()
    print(f"{name:12s} same_partition={same_partition(a,b)} weights_eq={np.allclose(m.weights.values, r['weights'])} sum_diff={np.nanmax(np.abs(s.sum_matched.values - r['sum_matched'])):.2e} nsub={a.max()+1}/{b.max()+1} py={tp:.2f}s")
