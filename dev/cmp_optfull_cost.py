import sys, warnings, time, numpy as np
sys.path.insert(0, "tests")
from rharness import run_r
import fastmatchit as fm
from fastmatchit import _design as D, _distance as DI
warnings.simplefilter("ignore")
d = fm.load_lalonde()
F = "treat ~ age + educ + race + married + nodegree + re74 + re75"
t = d.treat.values
def cost(sub, Z):
    tot = 0.0
    for s in np.unique(sub[sub >= 0]):
        mem = np.nonzero(sub == s)[0]
        tr = mem[t[mem] == 1]; co = mem[t[mem] == 0]
        tot += np.linalg.norm(Z[tr][:, None, :] - Z[co][None, :, :], axis=2).sum()
    return tot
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
 ("full_disc", "full", dict(link="probit", discard="both"), "link = 'probit', discard = 'both'"),
]
for name, meth, kw, rargs in cases:
    t0 = time.time()
    try:
        m = fm.matchit(F, data=d, method=meth, **kw)
    except Exception as e:
        print(f"{name:12s} PY ERROR {e}"); continue
    tp = time.time() - t0
    r = run_r(f"matchit({F}, data = d, method = '{meth}'{', ' + rargs if rargs else ''})", summary=False)
    if kw.get("distance") == "mahalanobis":
        Z = DI.transform_covariates(D.covs_matrix(m.X, 1/np.sqrt(2)).values, "mahalanobis", treat=t)
    else:
        Z = m.distance.values[:, None]
    sp = np.asarray(m.subclass.cat.codes); sr = np.nan_to_num(r["subclass"] - 1, nan=-1).astype(int)
    cp, cr = cost(sp, Z), cost(sr, Z)
    print(f"{name:12s} cost py={cp:.6f} R={cr:.6f} rel={(cp-cr)/max(cr,1e-12):+.2e} nmatched py/R={(sp>=0).sum()}/{(sr>=0).sum()} nsub={sp.max()+1}/{sr.max()+1} py={tp:.2f}s R={float(np.ravel(r['elapsed'])[0]):.2f}s")
