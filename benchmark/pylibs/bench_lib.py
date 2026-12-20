"""One run of one Python matching library:
    python bench_lib.py <library> <method-key> <csv> <out.json> [repeats]

Times the library's own matching call, including propensity score estimation, as in the main
benchmark (data loading excluded). Writes the matching weights (one per row of the data) so the
match can be compared with R MatchIt and checked for balance.
"""
import json
import pathlib
import sys
import time
import warnings

import numpy as np
import pandas as pd

warnings.simplefilter("ignore")
HERE = pathlib.Path(__file__).parent
FORMULA = json.loads((HERE.parent / "methods.json").read_text())["formula"]
COVS = ["x1", "x2", "x3", "x4", "x5", "x6", "b1", "cat"]


def numeric_frame(d):
    """Covariates as numbers (factor 'cat' as dummies), for libraries without formulas."""
    X = pd.get_dummies(d[COVS], columns=["cat"], drop_first=True, dtype=float)
    return X


# --------------------------------------------------------------------------- adapters
# Each adapter returns (callable that runs the match, function turning its result into weights).

def fastmatchit_run(key, d):
    import fastmatchit as fm
    spec = json.loads((HERE.parent / "methods.json").read_text())["methods"][key]["py"]
    kw = {k: v for k, v in spec.items() if not k.startswith("_")}

    def go():
        return fm.matchit(FORMULA, data=d, **kw)
    return go, lambda m: m.weights.to_numpy(float)


def fastmatchit_subclass(m):
    if m.subclass is None:
        return None
    return np.where(m.subclass.isna(), -1, m.subclass.cat.codes + 1).tolist()


PYMATCHIT = {
    "nearest": dict(method="nearest"),
    "nearest_caliper": dict(method="nearest", caliper=0.1),
    "nearest_ratio2": dict(method="nearest", ratio=2),
    "nearest_replace": dict(method="nearest", replace=True),
    "nearest_exact": dict(method="nearest", exact=["cat"]),
    "nearest_mahal": dict(method="nearest", distance="mahalanobis"),
    "optimal": dict(method="optimal"),
    "full": dict(method="full"),
    "subclass": dict(method="subclass"),
    "cem": dict(method="cem", cutpoints={v: 4 for v in ["x1", "x2", "x3", "x4", "x5", "x6"]}),
}


def pymatchit_run(key, d):
    from pymatchit import MatchIt
    kw = PYMATCHIT[key]

    def go():
        m = MatchIt(d, **kw)
        m.fit(FORMULA)
        return m
    return go, lambda m: np.asarray(pd.Series(m.weights).reindex(d.index).fillna(0.0), float)


def pymatchit_subclass(m):
    if m.matched_data is None or "subclass" not in m.matched_data:
        return None
    s = pd.to_numeric(m.matched_data["subclass"], errors="coerce").reindex(range(len(m.data)))
    codes = pd.factorize(s)[0] + 1
    return np.where(s.isna(), -1, codes).tolist()


def psmpy_run(key, d):
    # PsmPy: logistic propensity score, then 1:1 KD-tree nearest neighbor on the logit
    from psmpy import PsmPy
    if key not in ("nearest", "nearest_replace"):
        raise NotImplementedError
    X = numeric_frame(d)
    df = pd.concat([X, d[["treat"]]], axis=1)
    df["rid"] = np.arange(len(df))

    def go():
        psm = PsmPy(df, treatment="treat", indx="rid", exclude=[])
        psm.logistic_ps(balance=False)
        psm.kdtree_matched(matcher="propensity_logit", replacement=(key == "nearest_replace"),
                           caliper=None)
        return psm

    def weights(psm):
        w = np.zeros(len(d))
        ids = psm.df_matched["rid"].to_numpy()
        np.add.at(w, ids.astype(int), 1.0)
        return w
    return go, weights


def pysmatch_run(key, d):
    # pysmatch: logistic propensity score, then nearest neighbor within a threshold
    from pysmatch import Matcher
    if key not in ("nearest", "nearest_replace"):
        raise NotImplementedError
    X = numeric_frame(d)
    df = pd.concat([X, d[["treat"]]], axis=1)
    df["rid"] = np.arange(len(df))
    test, control = df[df.treat == 1], df[df.treat == 0]

    def go():
        m = Matcher(test, control, yvar="treat", exclude=["rid"], random_state=1)
        m.fit_scores(balance=False, nmodels=1)
        m.predict_scores()
        m.match(threshold=1.0, nmatches=1, method="min", replacement=(key == "nearest_replace"))
        return m

    def weights(m):
        w = np.zeros(len(d))
        ids = m.matched_data["rid"].to_numpy().astype(int)
        np.add.at(w, ids, 1.0)
        return (w > 0).astype(float)
    return go, weights


def causalml_run(key, d):
    # CausalML: NearestNeighborMatch on a propensity score from logistic regression
    from causalml.match import NearestNeighborMatch
    from sklearn.linear_model import LogisticRegression
    if key not in ("nearest", "nearest_replace", "nearest_ratio2"):
        raise NotImplementedError
    X = numeric_frame(d)

    def go():
        ps = LogisticRegression(C=1e12, max_iter=1000).fit(X, d.treat).predict_proba(X)[:, 1]
        df = pd.DataFrame({"treat": d.treat.to_numpy(), "ps": ps, "rid": np.arange(len(d))})
        nn = NearestNeighborMatch(caliper=1e9, replace=(key == "nearest_replace"),
                                  ratio=2 if key == "nearest_ratio2" else 1, shuffle=False,
                                  random_state=1)
        return nn.match(data=df, treatment_col="treat", score_cols=["ps"])

    def weights(mdf):
        w = np.zeros(len(d))
        np.add.at(w, mdf["rid"].to_numpy().astype(int), 1.0)
        return (w > 0).astype(float)
    return go, weights


COHORT = {
    "nearest": dict(), "nearest_caliper": dict(caliper=0.1, std_caliper=True),
    "nearest_ratio2": dict(ratio=2), "nearest_replace": dict(replace=True),
    "nearest_exact": dict(exact="cat"), "nearest_mahal": dict(distance="mahalanobis"),
    "optimal": dict(method="optimal"),
}


def cohortmatch_run(key, d):
    # cohortmatch: match(), subclassify() and cem() with its own defaults otherwise
    import cohortmatch as cm
    covs = COVS
    if key == "subclass":
        def go():
            return cm.subclassify(d, treatment="treat", covariates=covs, n_subclasses=6)
    elif key == "cem":
        def go():
            return cm.cem(d, treatment="treat", covariates=covs,
                          coarsening={v: 4 for v in ["x1", "x2", "x3", "x4", "x5", "x6"]})
    elif key in COHORT:
        kw = COHORT[key]

        def go():
            return cm.match(d, treatment="treat", covariates=covs, random_state=1, **kw)
    else:
        raise NotImplementedError

    def weights(r):
        w = r.weights
        return np.asarray(w.reindex(d.index).fillna(0.0), float)
    return go, weights


def matchstream_run(key, d):
    # match-stream (out-of-core matching on Polars frames): match_nn() and match_cem(); the
    # factor enters the score model as indicator variables, and exact matching and coarsened
    # exact matching use the factor column itself
    import polars as pl
    import match_stream as ms
    X = numeric_frame(d)
    covs = list(X.columns)
    X["treat"] = d["treat"].astype(int).to_numpy()
    X["cat"] = d["cat"].astype(str).to_numpy()
    X["rid"] = np.arange(len(d))
    P = pl.from_pandas(X)
    fml = "treat ~ " + " + ".join(covs)
    nn = {"nearest": {}, "nearest_caliper": dict(caliper=0.1), "nearest_ratio2": dict(n_matches=2),
          "nearest_replace": dict(replace=True), "nearest_exact": dict(exact="cat"),
          "nearest_mahal": dict(distance="mahalanobis")}
    if key in nn:
        kw = nn[key]

        def go():
            return ms.match_nn(fml, P, id="rid", verbose=False, **kw)
    elif key == "cem":
        cont = ["x1", "x2", "x3", "x4", "x5", "x6"]

        def go():
            return ms.match_cem("treat ~ " + " + ".join(cont), P, id="rid", verbose=False,
                                cutpoints={v: 4 for v in cont}, exact=["b1", "cat"])
    else:
        raise NotImplementedError

    def weights(r):
        w = r.weights().collect().to_pandas()
        out = np.zeros(len(d))
        out[w["rid"].to_numpy()] = w["weight"].to_numpy(float)
        return out
    return go, weights


LIBS = {"fastmatchit": fastmatchit_run, "cohortmatch": cohortmatch_run, "pymatchit-causal": pymatchit_run, "psmpy": psmpy_run,
        "pysmatch": pysmatch_run, "causalml": causalml_run, "match-stream": matchstream_run}


def main():
    """One fresh process per library, method and size, with the same rules for every library:
    the first call is timed as it comes (it includes any lazy compilation, such as Numba's,
    or caching a library does on first use), then up to `steady` further calls are timed while
    the process has spent under STEADY_BUDGET seconds in timed calls. Import and data loading
    are not timed."""
    lib, key, csv, out = sys.argv[1:5]
    steady = int(sys.argv[5]) if len(sys.argv) > 5 else 2
    d = pd.read_csv(csv)
    d["cat"] = d["cat"].astype("category")
    try:
        go, to_w = LIBS[lib](key, d)
    except NotImplementedError:
        pathlib.Path(out).write_text(json.dumps({"status": "not supported by the library"}))
        return
    t0 = time.perf_counter()
    res = go()
    first = time.perf_counter() - t0
    # checksum of the weights returned by every timed call (computed outside the timing), so
    # that stability across calls is checked for each call, not only the last
    w = to_w(res)
    sums = [_sha(w)]
    times = []
    spent = first
    for _ in range(steady):
        if spent > STEADY_BUDGET:
            break
        t0 = time.perf_counter()
        res = go()
        times.append(time.perf_counter() - t0)
        spent += times[-1]
        w = to_w(res)
        sums.append(_sha(w))
    rec = {"status": "ok", "first_seconds": first,
           "steady_seconds": float(np.median(times)) if times else None, "steady_all": times,
           "weights_sha256_calls": sums, "weights": w.tolist()}
    sub = {"fastmatchit": fastmatchit_subclass, "pymatchit-causal": pymatchit_subclass}.get(lib)
    if sub is not None:
        s_ = sub(res)
        if s_ is not None:
            rec["subclass"] = s_
    pathlib.Path(out).write_text(json.dumps(rec))


STEADY_BUDGET = 60.0


def _sha(w):
    """SHA-256 of a weight vector, as serialized in the result file."""
    import hashlib
    return hashlib.sha256(json.dumps(np.asarray(w, float).tolist()).encode()).hexdigest()


if __name__ == "__main__":
    main()
