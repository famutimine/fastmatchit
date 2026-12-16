import sys, warnings, time, numpy as np
sys.path.insert(0, "tests")
from rharness import run_r
import fastmatchit as fm
warnings.simplefilter("ignore")
d = fm.load_lalonde()
F = "treat ~ age + educ + race + married + nodegree + re74 + re75"
cases = [("gam", "treat ~ s(age) + s(educ) + race + married + nodegree + re74 + re75", {}, ""),
         ("gbm", F, {}, ""), ("lasso", F, {}, ""), ("ridge", F, {}, ""), ("elasticnet", F, {}, ""),
         ("rpart", F, {}, ""), ("randomforest", F, {}, ""), ("nnet", F, {"size": 4}, "distance.options = list(size = 4)"),
         ("bart", F, {}, ""), ("cbps", F, {}, None)]
for dist, f, opts, rargs in cases:
    t0 = time.time()
    try:
        m = fm.matchit(f, data=d, method=None, distance=dist, distance_options=opts, random_state=1)
    except Exception as e:
        import traceback; traceback.print_exc(); print(dist, "PY ERROR", e); continue
    tp = time.time() - t0
    if rargs is None:
        print(f"{dist:13s} py={tp:.2f}s (R package not available for comparison) ps range {m.distance.min():.3f}-{m.distance.max():.3f}"); continue
    try:
        r = run_r(f"matchit({f}, data = d, method = NULL, distance = '{dist}'{', ' + rargs if rargs else ''})", pre="set.seed(1)", summary=False)
    except Exception as e:
        print(dist, "R ERROR", str(e)[-200:]); continue
    c = np.corrcoef(m.distance.values, r["distance"])[0, 1]
    mad = np.mean(np.abs(m.distance.values - r["distance"]))
    print(f"{dist:13s} corr={c:.4f} mean|diff|={mad:.4f} py={tp:.2f}s R={float(np.ravel(r['elapsed'])[0]):.2f}s")
