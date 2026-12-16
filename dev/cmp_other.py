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
cases = [
 ("exact", "exact", dict(), "", "treat ~ race + married + nodegree"),
 ("exact_ate", "exact", dict(estimand="ATE"), "estimand = 'ATE'", "treat ~ race + married + nodegree + educ"),
 ("cem", "cem", dict(), "", F),
 ("cem_ate", "cem", dict(estimand="ATE"), "estimand = 'ATE'", F),
 ("cem_cuts", "cem", dict(cutpoints={"age": 4, "re74": "q4", "educ": [8, 12]}), "cutpoints = list(age = 4, re74 = 'q4', educ = c(8, 12))", F),
 ("cem_fd", "cem", dict(cutpoints="fd"), "cutpoints = 'fd'", "treat ~ age + educ + race + married + nodegree"),
 ("cem_group", "cem", dict(grouping={"race": [["black"], ["hispan", "white"]]}), "grouping = list(race = list('black', c('hispan', 'white')))", F),
 ("cem_k2k", "cem", dict(k2k=True), "k2k = TRUE", "treat ~ age + educ + race + married + nodegree"),
 ("cem_k2k_euc", "cem", dict(k2k=True, k2k_method="euclidean"), "k2k = TRUE, k2k.method = 'euclidean'", "treat ~ age + educ + race + married + nodegree"),
 ("cem_k2k_man", "cem", dict(k2k=True, k2k_method="manhattan"), "k2k = TRUE, k2k.method = 'manhattan'", "treat ~ age + educ + race + married + nodegree"),
 ("subclass", "subclass", dict(), "", F),
 ("subclass_ate", "subclass", dict(estimand="ATE", subclass=10), "estimand = 'ATE', subclass = 10", F),
 ("subclass_minn", "subclass", dict(subclass=20, min_n=2), "subclass = 20, min.n = 2", F),
 ("subclass_q", "subclass", dict(subclass=[.1, .3, .5, .9]), "subclass = c(.1, .3, .5, .9)", F),
 ("subclass_minn0", "subclass", dict(subclass=25, min_n=0, discard="both"), "subclass = 25, min.n = 0, discard = 'both'", F),
 ("card", "cardinality", dict(), "", F),
 ("card_tols", "cardinality", dict(tols=0.01, ratio=2), "tols = .01, ratio = 2", F),
 ("card_profile", "cardinality", dict(ratio=np.nan), "ratio = NA", F),
 ("card_ate", "cardinality", dict(estimand="ATE"), "estimand = 'ATE'", F),
 ("card_mahvars", "cardinality", dict(mahvars=["age", "educ", "re74"]), "mahvars = ~age + educ + re74", F),
 ("card_exact", "cardinality", dict(exact=["married"]), "exact = ~married", F),
 ("none", None, dict(), "", F),
]
for name, meth, kw, rargs, f in cases:
    t0 = time.time()
    try:
        m = fm.matchit(f, data=d, method=meth, **kw)
    except Exception as e:
        import traceback; traceback.print_exc(); print(f"{name:14s} PY ERROR {e}"); continue
    tp = time.time() - t0
    mstr = "NULL" if meth is None else f"'{meth}'"
    try:
        r = run_r(f"matchit({f}, data = d, method = {mstr}{', ' + rargs if rargs else ''})")
    except Exception as e:
        print(f"{name:14s} R ERROR {str(e)[-150:]}"); continue
    wok = np.allclose(m.weights.values, r["weights"], atol=1e-6)
    part = ""
    if m.subclass is not None and "subclass" in r:
        a = np.asarray(m.subclass.cat.codes); b = np.nan_to_num(r["subclass"] - 1, nan=-1).astype(int)
        part = f"same_partition={same_partition(a, b)}"
    s = m.summary()
    rs = r["sum_matched"]
    sd = np.nanmax(np.abs(s.sum_matched.values[:, :rs.shape[1]] - rs)) if s.sum_matched.shape[0] == rs.shape[0] else f"shape {s.sum_matched.shape} vs {rs.shape}"
    print(f"{name:14s} weights_eq={wok} {part} sum_diff={sd if isinstance(sd,str) else f'{sd:.2e}'} nmatched={int((m.weights>0).sum())}/{int((r['weights']>0).sum())} py={tp:.2f}s R={float(np.ravel(r['elapsed'])[0]):.2f}s")
