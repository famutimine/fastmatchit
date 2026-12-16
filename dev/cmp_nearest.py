import sys, warnings, numpy as np
sys.path.insert(0, "tests")
from rharness import run_r
import fastmatchit as fm
warnings.simplefilter("ignore")
d = fm.load_lalonde()
d["sw"] = np.random.default_rng(1).uniform(0.5, 2, len(d)).round(3)
d.to_csv("/tmp/lalonde_sw.csv")
F = "treat ~ age + educ + race + married + nodegree + re74 + re75"
FR = "treat ~ age + educ + race + married + nodegree + re74 + re75"
cases = [
 ("replace", dict(replace=True), "replace = TRUE"),
 ("ratio2", dict(ratio=2), "ratio = 2"),
 ("ratio3rep", dict(ratio=3, replace=True), "ratio = 3, replace = TRUE"),
 ("cal", dict(caliper=0.1), "caliper = 0.1"),
 ("calcov", dict(caliper={"": 0.25, "age": 5}, std_caliper={"": True, "age": False}), "caliper = c(.25, age = 5), std.caliper = c(TRUE, FALSE)"),
 ("negcal", dict(caliper=-0.05), "caliper = -0.05"),
 ("exact", dict(exact=["race"]), "exact = ~race"),
 ("exact2r", dict(exact=["race", "married"], ratio=2), "exact = ~race + married, ratio = 2"),
 ("mahvars_cal", dict(mahvars=["age", "educ", "re74"], caliper=0.2), "mahvars = ~age + educ + re74, caliper = .2"),
 ("mahal", dict(distance="mahalanobis"), "distance = 'mahalanobis'"),
 ("robmahal", dict(distance="robust_mahalanobis"), "distance = 'robust_mahalanobis'"),
 ("scaledeuc", dict(distance="scaled_euclidean", replace=True), "distance = 'scaled_euclidean', replace = TRUE"),
 ("euc_exact", dict(distance="euclidean", exact=["married"]), "distance = 'euclidean', exact = ~married"),
 ("smallest", dict(m_order="smallest"), "m.order = 'smallest'"),
 ("closest", dict(m_order="closest"), "m.order = 'closest'"),
 ("farthest", dict(m_order="farthest", ratio=2), "m.order = 'farthest', ratio = 2"),
 ("data", dict(m_order="data"), "m.order = 'data'"),
 ("atc", dict(estimand="ATC"), "estimand = 'ATC'"),
 ("discard", dict(discard="both"), "discard = 'both'"),
 ("discard_re", dict(discard="control", reestimate=True), "discard = 'control', reestimate = TRUE"),
 ("reuse2", dict(reuse_max=2), "reuse.max = 2"),
 ("varratio", dict(ratio=2, max_controls=4), "ratio = 2, max.controls = 4"),
 ("antiexact", dict(antiexact=["married"], replace=True), "antiexact = ~married, replace = TRUE"),
 ("probit", dict(link="probit"), "link = 'probit'"),
 ("linlogit", dict(distance="linear.logit", caliper=0.2), "link = 'linear.logit', caliper = .2"),
 ("cloglog", dict(link="cloglog"), "link = 'cloglog'"),
 ("cauchit", dict(link="cauchit"), "link = 'cauchit'"),
 ("sweights", dict(s_weights="sw"), "s.weights = ~sw"),
 ("mahcal_cov", dict(distance="mahalanobis", caliper={"age": 3}, std_caliper=False), "distance = 'mahalanobis', caliper = c(age = 3), std.caliper = FALSE"),
 ("unitid", dict(unit_id=["educ"], ratio=1), "unit.id = ~educ"),
]
fails = 0
for name, kw, rargs in cases:
    datafile = "/tmp/lalonde_sw.csv"
    try:
        m = fm.matchit(F, data=d, method="nearest", **kw)
    except Exception as e:
        print(f"{name:12s} PY ERROR {e!r}"); fails += 1; continue
    try:
        r = run_r(f"matchit({FR}, data = d, method = 'nearest', {rargs})", data_csv=datafile)
    except Exception as e:
        print(f"{name:12s} R ERROR {str(e)[-200:]}"); continue
    ok_w = np.allclose(m.weights.values, r["weights"], atol=1e-8)
    s = m.summary(improvement=True)
    dm = np.nanmax(np.abs(s.sum_matched.values - r["sum_matched"])) if s.sum_matched.shape == r["sum_matched"].shape else "shape"
    mmok = ""
    if "mm" in r and m._mm is not None:
        a = m._mm; b = r["mm"]
        k = min(a.shape[1], b.shape[1])
        mmok = f"mm_eq={np.mean(np.sort(a[:, :k],1) == np.sort(b[:, :k],1)):.4f}"
    status = "OK " if ok_w else "DIFF"
    if not ok_w: fails += 1
    print(f"{name:12s} {status} w_maxdiff={np.abs(m.weights.values - r['weights']).max():.2e} sum_diff={dm if isinstance(dm,str) else f'{dm:.2e}'} {mmok} nmatched={int((m.weights>0).sum())}/{int((r['weights']>0).sum())}")
print("fails", fails)
