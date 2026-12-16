import sys, warnings, time, numpy as np
sys.path.insert(0, "tests")
from rharness import run_r
import fastmatchit as fm
warnings.simplefilter("ignore")
d = fm.load_lalonde()
F = "treat ~ age + educ + race + married + nodegree + re74 + re75"
def same_partition(a, b):
    a = np.asarray(a); b = np.asarray(b)
    a = np.where(np.isnan(a), -1, a) if a.dtype.kind == 'f' else a
    b = np.where(np.isnan(b), -1, b)
    if ((a < 0) != (b < 0)).any(): return False
    m = a >= 0
    import collections
    pairs = set(zip(a[m], b[m]))
    return len(pairs) == len(set(a[m])) == len(set(b[m]))
cases = [
 ("opt", "optimal", dict(), ""),
 ("opt_r2", "optimal", dict(ratio=2), "ratio = 2"),
 ("opt_exact", "optimal", dict(exact=["married"]), "exact = ~married"),
 ("opt_mahal", "optimal", dict(distance="mahalanobis"), "distance = 'mahalanobis'"),
 ("opt_atc", "optimal", dict(estimand="ATC"), "estimand = 'ATC'"),
 ("opt_var", "optimal", dict(ratio=1.5, max_controls=3), "ratio = 1.5, max.controls = 3"),
 ("opt_r3", "optimal", dict(ratio=3), "ratio = 3"),
 ("full", "full", dict(), ""),
 ("full_ate", "full", dict(estimand="ATE"), "estimand = 'ATE'"),
 ("full_cal", "full", dict(caliper=0.1), "caliper = .1"),
 ("full_exact", "full", dict(exact=["race"]), "exact = ~race"),
 ("full_mahal", "full", dict(distance="mahalanobis"), "distance = 'mahalanobis'"),
 ("full_maxc", "full", dict(max_controls=3), "max.controls = 3"),
 ("full_minmax", "full", dict(min_controls=0.5, max_controls=2), "min.controls = .5, max.controls = 2"),
 ("full_mean", "full", dict(mean_controls=1), "mean.controls = 1"),
 ("full_probit_disc", "full", dict(link="probit", discard="both"), "link = 'probit', discard = 'both'"),
]
for name, meth, kw, rargs in cases:
    t = time.time()
    try:
        m = fm.matchit(F, data=d, method=meth, **kw)
    except Exception as e:
        import traceback; traceback.print_exc(); print(name, "PY ERROR", e); continue
    tp = time.time() - t
    r = run_r(f"matchit({F}, data = d, method = '{meth}'{', ' + rargs if rargs else ''})")
    sub = np.asarray(m.subclass.cat.codes)
    part = same_partition(sub, r["subclass"] - 1)
    wok = np.allclose(m.weights.values, r["weights"], atol=1e-8)
    s = m.summary()
    sd = np.nanmax(np.abs(s.sum_matched.values - r["sum_matched"]))
    print(f"{name:16s} weights_equal={wok} same_subclasses={part} sum_maxdiff={sd:.2e} py={tp:.2f}s R={float(np.ravel(r["elapsed"])[0]):.2f}s nsub={sub.max()+1}")
