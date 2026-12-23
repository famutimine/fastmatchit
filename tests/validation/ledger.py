"""Case-level comparison of fastmatchit with the stored R MatchIt results.

Every configuration is classified into exactly one category:

  identical                    same weights, same pairs (nearest) or the same subclasses up to
                               relabeling (other methods), same balance table, same counts
  equal weights, other pairs   same weights and balance, but different pairs or subclasses
  tie at first divergence      nearest neighbor: the first unit (in matching order) whose
                               match differs has two candidates at the same distance (within
                               1e-9 of the distance scale) under both packages' distances
  tie at first divergence,     as above with fastmatchit's distances only, for a covariate
  R side not checked           distance whose divergence on this platform is not among the
                               stored R distances (other BLAS builds); never in the paper
  replayed tie                 exact neighbor replay or exhaustive k:k distance check
  unresolved                   any other difference (counted, never explained away)
  lower total distance         optimal/full: smaller total within-subclass distance than R
  equal total distance         optimal/full: same total (identical or different subclasses)
  different retention          optimal/full: a different number of units retained
  higher total distance        optimal/full: larger total than R (a failure)
  error, same reason           both raise an error for the same documented condition (see
                               ERROR_CONDITIONS) and with the same normalized full message
  error mismatch               only one package raises, or the reasons differ (a failure)

Balance tables are compared by row and column name (factor-level names are compared without
separators: R writes "raceblack", fastmatchit "race_black"); a missing or extra row or column
is a difference. Structure (pairs or subclasses) must be available on both sides; when it is
not, the case cannot be "identical". For every design with subclasses the ledger also counts
the units whose set of subclass companions differs (label-invariant), which can exceed the
number of units whose weight differs.

Ties: for score-based nearest neighbor matching the two candidate distances are recomputed
from both packages' scores. For Mahalanobis and other covariate distances, the R-side
distances come from tests/fixtures/r_ties.json, computed in R with MatchIt's own covariate
transformation (tests/validation/r_ties.R); without them the case is "unresolved". Only the
first divergent decision is checked: later differences are consequences of it under both
packages' rules, but are not themselves verified to be ties.

Run as a script to write the ledger CSV and the summary table:
    python tests/validation/ledger.py OUTPUT_DIR
"""
from __future__ import annotations

import gzip
import json
import pathlib
import re
import sys
import warnings

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).parent
FIX = HERE.parent / "fixtures"
sys.path.insert(0, str(HERE))
from grid import DATASETS, configs, add_derived  # noqa: E402

TIE_TOL = 1e-9
ERROR_CONDITIONS = {
    "glm without valid starting values": r"no valid set of coefficients has been found",
    "subclass min_n cannot be met": r"not enough units to fit \d+ treated and control units",
    "cem matched no units": r"no units were matched",
    "cardinality matched no units": r"no units were matched; .*tols",
}
STRICT = {"identical", "lower total distance", "equal total distance", "error, same reason"}
FAILURES = {"higher total distance", "error mismatch"}


def load_reference():
    p = FIX / "r_validation.json.gz"
    return json.loads(gzip.decompress(p.read_bytes()))


_DATA = {}


def data(name):
    if name not in _DATA:
        d = pd.read_csv(FIX / "data" / DATASETS[name]["file"], index_col=0)
        if name == "ggi":
            d["ward"] = pd.Categorical(d["ward"])        # integer levels, sorted as R's factor()
        _DATA[name] = add_derived(d)
    return _DATA[name]


def _arr(v):
    return np.array([np.nan if x is None else x for x in v], float)


def _norm_msg(s):
    s = re.sub(r"^\(from \S*\)\s+", "", str(s).strip())   # R's "(from `stats::glm()`)" prefix
    return " ".join(re.sub(r"[^a-z0-9 ]", " ", s.lower()).split())


def _condition(s):
    """Documented error condition of a message (None if not recognized)."""
    s = " ".join(str(s).lower().split())
    hits = [k for k, pat in ERROR_CONDITIONS.items() if re.search(pat, s)]
    return hits[-1] if hits else None


def _norm_name(s):
    return re.sub(r"[^0-9a-z]", "", str(s).lower())


def _companion_differences(a, b):
    """Units whose set of subclass companions (other members of their subclass, or none
    when unmatched) differs between two labelings; invariant to the labels themselves."""
    def sets(sub):
        sub = np.asarray(sub)
        out = [frozenset()] * len(sub)
        for s_ in np.unique(sub[sub >= 0]):
            mem = np.nonzero(sub == s_)[0]
            fs = frozenset(mem.tolist())
            for i in mem:
                out[i] = fs
        return out
    sa, sb = sets(a), sets(b)
    return int(sum(x != y for x, y in zip(sa, sb)))


_RTIES = None


def _r_ties():
    global _RTIES
    if _RTIES is None:
        p = FIX / "r_ties.json"
        _RTIES = json.loads(p.read_text()) if p.exists() else {}
    return _RTIES


def _partition_equal(a, b):
    a = np.asarray(a)
    b = np.asarray(b)
    if ((a < 0) != (b < 0)).any():
        return False
    ka, kb = a[a >= 0], b[b >= 0]
    pairs = set(zip(ka.tolist(), kb.tolist()))
    return len(pairs) == len(set(ka.tolist())) == len(set(kb.tolist()))


def _py_pairs(m):
    if m._mm is None:
        return None
    mm = np.asarray(m._mm)
    rows = np.asarray(m._focal_idx)
    return {int(r): sorted(int(c) for c in mm[k] if c >= 0) for k, r in enumerate(rows)}


def _r_pairs(ref, t=None, focal=1):
    if "mm" not in ref:
        # older fixtures: rebuild pairs from subclasses (one focal unit per subclass)
        if t is None or "subclass" not in ref:
            return None
        sub = np.array([-1 if v is None else v for v in ref["subclass"]], int)
        out = {}
        for s in np.unique(sub[sub > 0]):
            mem = np.nonzero(sub == s)[0]
            f = mem[t[mem] == focal]
            if len(f) != 1:
                return None
            out[int(f[0])] = sorted(int(c) for c in mem[t[mem] != focal])
        return out
    mm = np.array([[(-1 if c is None else c) for c in row] for row in ref["mm"]], int)
    if mm.ndim == 1:
        mm = mm[:, None]
    return {int(r): sorted(int(c) for c in mm[k] if c >= 0) for k, r in enumerate(ref["mm_rows"])}


def _cost(sub, x, t):
    tot = 0.0
    sub = np.asarray(sub)
    for s in np.unique(sub[sub >= 0]):
        mem = np.nonzero(sub == s)[0]
        a, b = mem[t[mem] == 1], mem[t[mem] == 0]
        tot += np.abs(x[a][:, None] - x[b][None, :]).sum()
    return tot


def _ess(w):
    """Effective sample size of the returned matching weights (Kish), the quantity reported in
    the ess_* columns. With sampling weights, the ess_*_product columns use the products of
    matching and sampling weights."""
    w = w[w > 0]
    return float(w.sum() ** 2 / (w ** 2).sum()) if len(w) else 0.0


def _match_space(ds, cfg, d, m):
    """Function returning the distance between rows i and j as fastmatchit computes it."""
    from fastmatchit import _design as D
    from fastmatchit._distance import transform_covariates
    py = cfg["py"]
    dist = py.get("distance")
    metric = dist if isinstance(dist, str) and dist in (
        "mahalanobis", "robust_mahalanobis", "euclidean", "scaled_euclidean") else None
    if metric is None and "mahvars" not in py:
        x = m.distance.to_numpy()
        return lambda i, j: abs(x[i] - x[j])
    formula = cfg["formula"] or DATASETS[ds]["formula"]
    _, rhs = D.split_formula(formula)
    fr = D.model_frame(rhs, d) if metric else D.variable_input(py["mahvars"], d, "mahvars")
    X = D.covs_matrix(fr, factor_scale=1 / np.sqrt(2)).values
    t = m.treat.to_numpy()
    Z = transform_covariates(X, metric or "mahalanobis", treat=t,
                             s_weights=None, discarded=m.discarded.to_numpy())
    return lambda i, j: float(np.sqrt(((Z[i] - Z[j]) ** 2).sum()))


def _first_divergence(ds, cfg, d, m, ref, py_pairs, r_pairs):
    """First focal unit (in processing order) whose matched controls differ, with the
    distances to the two packages' choices."""
    # processing order as in MatchIt: by propensity score for "largest"/"smallest" (the
    # default when a score exists), data order otherwise ("closest"/"farthest" use data
    # order here, so the reported unit is the first in data order)
    mo = cfg["py"].get("m_order") or ("largest" if m.distance is not None else "data")
    order_rows = sorted(py_pairs)
    if m.distance is not None and mo in ("largest", "smallest"):
        x = m.distance.to_numpy()
        order_rows = sorted(py_pairs, key=lambda r: (-x[r] if mo == "largest" else x[r], r))
    dfun = _match_space(ds, cfg, d, m)
    rx = _arr(ref["distance"]) if "distance" in ref else None
    for i in order_rows:
        a, b = py_pairs.get(i, []), r_pairs.get(i, [])
        if a == b:
            continue
        sa, sb = set(a) - set(b), set(b) - set(a)
        if not sa or not sb:
            return dict(unit=i, verdict="unresolved", note="a unit matched in only one package")
        ca, cb = min(sa), min(sb)
        da, db = dfun(i, ca), dfun(i, cb)
        score_based = "mahvars" not in cfg["py"] and not isinstance(cfg["py"].get("distance"), str)
        if score_based:
            # differences of scores: rounding error scales with the scores themselves
            x = m.distance.to_numpy()
            scale = max(abs(x[i]), abs(x[ca]), abs(x[cb]))
        else:
            scale = max(abs(da), abs(db))
        tie_py = abs(da - db) <= TIE_TOL * max(scale, 1e-300)
        out = dict(unit=i, py_control=ca, r_control=cb, d_py=da, d_r=db)
        tie_r = False
        if score_based and rx is not None:
            ra, rb = abs(rx[i] - rx[ca]), abs(rx[i] - rx[cb])
            out.update(r_d_py=ra, r_d_r=rb, r_check="R scores")
            tie_r = abs(ra - rb) <= TIE_TOL * max(abs(rx[i]), abs(rx[ca]), abs(rx[cb]), 1e-300)
        elif not score_based:
            rt = _r_ties().get(f"{ds}/{cfg['name']}")
            supplemental = FIX / "r_ties_linux.json"
            other = json.loads(supplemental.read_text()).get(f"{ds}/{cfg['name']}") if supplemental.exists() else None
            rt = next((z for z in (rt, other) if z and z["unit"] == i and
                       z["py_control"] == ca and z["r_control"] == cb), None)
            if rt:
                ra, rb = rt["d_py_control"], rt["d_r_control"]
                if "d_py_control_hex" in rt:      # exact doubles computed in R
                    ra = float.fromhex(rt["d_py_control_hex"])
                    rb = float.fromhex(rt["d_r_control_hex"])
                out.update(r_d_py=ra, r_d_r=rb, r_check="R covariate transformation",
                           r_d_difference=float(rt["difference"]) if "difference" in rt else rb - ra)
                tie_r = abs(ra - rb) <= TIE_TOL * max(abs(ra), abs(rb), 1e-300)
            else:
                out["r_check"] = "R distances not available"
        if tie_py and tie_r:
            out["verdict"] = "tie at first divergence"
        elif tie_py and out.get("r_check") == "R distances not available":
            # the stored R distances cover the divergences observed on the platforms of the
            # paper; another build of the linear algebra libraries can diverge elsewhere
            out["verdict"] = "tie at first divergence, R side not checked"
        else:
            out["verdict"] = "unresolved"
        return out
    return dict(verdict="unresolved", note="no divergence found in pair lists")


def classify(ds, cfg, ref):
    import fastmatchit as fm
    d = data(ds)
    formula = cfg["formula"] or DATASETS[ds]["formula"]
    row = dict(dataset=ds, config=cfg["name"], method=cfg["method"], check=cfg["check"])
    err = None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            m = fm.matchit(formula, data=d, method=cfg["method"], **cfg["py"])
        except Exception as e:            # noqa: BLE001 - classified below, never ignored
            err = f"{type(e).__name__}: {e}"
    if "error" in ref or err is not None:
        row["r_error"] = ref.get("error")
        row["py_error"] = err
        py_msg = err.split(": ", 1)[-1] if err is not None else None
        row["r_condition"] = _condition(ref["error"]) if "error" in ref else None
        row["py_condition"] = _condition(py_msg) if py_msg is not None else None
        if "error" in ref and err is not None and row["r_condition"] is not None and \
                row["r_condition"] == row["py_condition"] and \
                _norm_msg(ref["error"]) == _norm_msg(py_msg):
            row["category"] = "error, same reason"
        else:
            row["category"] = "error mismatch"
        return row
    t = m.treat.to_numpy()
    w = m.weights.to_numpy()
    rw = _arr(ref["weights"])
    differ = np.abs(w - rw) > 1e-8
    row.update(n_differ=int(differ.sum()), n_differ_treated=int((differ & (t == 1)).sum()),
               n_differ_control=int((differ & (t == 0)).sum()),
               matched_treated_py=int(((w > 0) & (t == 1)).sum()),
               matched_control_py=int(((w > 0) & (t == 0)).sum()),
               matched_treated_r=int(((rw > 0) & (t == 1)).sum()),
               matched_control_r=int(((rw > 0) & (t == 0)).sum()),
               ess_control_py=_ess(w[t == 0]), ess_control_r=_ess(rw[t == 0]),
               ess_treated_py=_ess(w[t == 1]), ess_treated_r=_ess(rw[t == 1]))
    sw_col = cfg["py"].get("s_weights")
    if sw_col:
        sw = d[sw_col].to_numpy(float)
        row.update(ess_control_product_py=_ess(w[t == 0] * sw[t == 0]),
                   ess_control_product_r=_ess(rw[t == 0] * sw[t == 0]))
    else:
        row.update(ess_control_product_py=np.nan, ess_control_product_r=np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sm = m.summary().sum_matched
    # explicit matching of named rows and columns
    rr_names = [_norm_name(x) for x in ref.get("sum_rows", [])]
    pr_names = [_norm_name(x) for x in sm.index]
    rc_names = list(ref.get("sum_cols", []))
    rmat = pd.DataFrame([[np.nan if v is None else v for v in rr] for rr in ref["sum_matched"]],
                        index=rr_names, columns=rc_names, dtype=float)
    pmat = pd.DataFrame(sm.to_numpy(float), index=pr_names, columns=list(sm.columns))
    same_rows = sorted(rr_names) == sorted(pr_names) and len(set(rr_names)) == len(rr_names)
    same_cols = set(rc_names) == set(pmat.columns)
    agree = {}
    if same_rows:
        for c in rc_names:
            if c in pmat.columns:
                agree[c] = bool(np.allclose(pmat.loc[rr_names, c].to_numpy(),
                                            rmat[c].to_numpy(), atol=1e-6, rtol=1e-6,
                                            equal_nan=True))
    pair_col = "Std. Pair Dist."
    same_bal = same_rows and same_cols and all(agree.values())
    same_bal_weights = same_rows and all(v for c, v in agree.items() if c != pair_col) and \
        set(rc_names) - {pair_col} <= set(pmat.columns)
    row["balance_identical"] = bool(same_bal)
    row["balance_columns_differ"] = ";".join(c for c, v in agree.items() if not v) if same_rows \
        else "row names differ"
    smd = "Std. Mean Diff."
    covs = [n_ for n_ in rr_names if n_ != "distance"]
    if same_rows and smd in agree and covs:
        dsm = np.abs(pmat.loc[covs, smd].to_numpy() - rmat.loc[covs, smd].to_numpy())
        row["max_abs_smd_diff"] = float(np.nanmax(dsm))
        row["max_abs_smd_py"] = float(np.nanmax(np.abs(pmat.loc[covs, smd].to_numpy())))
        row["max_abs_smd_r"] = float(np.nanmax(np.abs(rmat.loc[covs, smd].to_numpy())))
    if m.distance is not None and "distance" in ref and cfg["method"] != "cem":
        rx_ = _arr(ref["distance"])
        ok_ = np.isfinite(rx_)
        if ok_.any():
            row["score_max_abs_diff"] = float(np.nanmax(np.abs(m.distance.to_numpy()[ok_] - rx_[ok_])))
    py_pairs = _py_pairs(m)
    r_pairs = _r_pairs(ref, t, 0 if m.estimand == "ATC" else 1) if cfg["method"] == "nearest" \
        and not cfg["py"].get("replace") else _r_pairs(ref)
    if m.subclass is not None and "subclass" in ref:
        psub_ = np.asarray(pd.to_numeric(m.subclass.astype(object)).fillna(-1), int)
        rsub_ = np.array([-1 if v is None else v for v in ref["subclass"]], int)
        row["n_companions_differ"] = _companion_differences(psub_, rsub_)
    if py_pairs is not None and r_pairs is not None:
        same_struct = py_pairs == r_pairs
        row["pairs_identical"] = bool(same_struct)
    elif m.subclass is not None and "subclass" in ref:
        same_struct = _partition_equal(psub_, rsub_)
        row["partition_identical"] = bool(same_struct)
    else:
        same_struct = None                 # structure not available: never "identical"
        row["structure"] = "not available"
    if (cfg["method"] == "quick" and ds in ("lalonde", "lalonde_dw", "ggi")) or (
            ds == "ggi" and cfg["name"] in ("cem_k2k", "nearest_cauchit")):
        # Descriptive sensitivity only. The outcome does not enter the match.
        y = d["voted98" if ds == "ggi" else "re78"].to_numpy(float)
        for side, weights in (("py", w), ("r", rw)):
            row["contrast_" + side] = float(
                np.average(y[t == 1], weights=weights[t == 1]) -
                np.average(y[t == 0], weights=weights[t == 0]))
        if cfg["name"] == "nearest_cauchit":
            row["iterations"] = m.model.iter
            row["converged"] = m.model.converged
            row["separating_indicator"] = m.model.separating_indicator
    if cfg["check"] == "cost":
        x = _arr(ref["distance"]) if "distance" in ref else m.distance.to_numpy()
        psub = np.asarray(pd.to_numeric(m.subclass.astype(object)).fillna(-1), int)
        rsub = np.array([-1 if v is None else v - 1 for v in ref["subclass"]], int)
        cp, cr = _cost(psub, x, t), _cost(rsub, x, t)
        row.update(total_py=cp, total_r=cr, total_ratio=cp / cr if cr > 0 else np.nan)
        same_counts = row["matched_treated_py"] == row["matched_treated_r"] and \
            row["matched_control_py"] == row["matched_control_r"]
        if not same_counts:
            row["category"] = "different retention"
        elif cp < cr * (1 - 1e-9) - 1e-12:
            row["category"] = "lower total distance"
        elif cp <= cr * (1 + 1e-9) + 1e-12:
            row["category"] = "equal total distance"
            row["partition_identical"] = _partition_equal(psub, rsub)
        else:
            row["category"] = "higher total distance"
        return row
    if not differ.any() and same_bal and same_struct is True:
        row["category"] = "identical"
    elif not differ.any() and same_bal_weights:
        row["category"] = "equal weights, other pairs"
    elif cfg["method"] == "nearest" and py_pairs is not None and r_pairs is not None:
        tr = _first_divergence(ds, cfg, d, m, ref, py_pairs, r_pairs)
        row.update({f"div_{k_}": v for k_, v in tr.items() if k_ != "verdict"})
        row["category"] = tr["verdict"]
    elif cfg["method"] == "quick" or (ds == "ggi" and cfg["name"] == "cem_k2k"):
        import replay
        row["category"] = "unresolved"
        try:
            if cfg["method"] == "quick" and ds in replay.DATA:
                report = replay.verify_quick(ds, m, ref, t, m.estimand)
            elif cfg["name"] == "cem_k2k":
                for pairs, weights in ((py_pairs, w), (r_pairs, rw)):
                    expected = np.zeros(len(t))
                    for u, controls in pairs.items():
                        if controls:
                            expected[u] = expected[controls] = 1
                    np.testing.assert_array_equal(expected, weights)
                report = replay.verify_cem(d, t, py_pairs, r_pairs)
            else:
                return row
        except (AssertionError, ValueError, FileNotFoundError, KeyError) as exc:
            row["replay_error"] = str(exc)[:300]
        else:
            row.update(report)
            row["category"] = "replayed tie"
    else:
        row["category"] = "unresolved"
    return row


def build(out_dir=None):
    ref = load_reference()
    expected = {(ds, c["name"]) for ds in DATASETS for c in configs(ds)}
    stored = {(ds, k) for ds in DATASETS for k in ref.get(ds, {})}
    if expected != stored:
        raise RuntimeError(f"reference keys differ from the grid: missing {sorted(expected - stored)}, "
                           f"extra {sorted(stored - expected)}")
    rows = [classify(ds, c, ref[ds][c["name"]]) for ds in DATASETS for c in configs(ds)]
    led = pd.DataFrame(rows)
    summ = led.pivot_table(index="method", columns="category", values="config", aggfunc="count",
                           fill_value=0)
    summ["total"] = summ.sum(axis=1)
    if out_dir is not None:
        out = pathlib.Path(out_dir)
        out.mkdir(parents=True, exist_ok=True)
        led.to_csv(out / "validation_ledger.csv", index=False)
        summ.to_csv(out / "validation_summary.csv")
        import platform
        import fastmatchit as fm
        import numpy, scipy
        env = dict(python=platform.python_version(), platform=platform.platform(),
                   fastmatchit=fm.__version__, numpy=numpy.__version__, scipy=scipy.__version__,
                   r=ref.get("_versions"))
        (out / "validation_environment.json").write_text(json.dumps(env, indent=1))
    return led, summ


if __name__ == "__main__":
    led, summ = build(sys.argv[1] if len(sys.argv) > 1 else None)
    print(summ.to_string())
    print("\nnon-strict cases:")
    print(led.loc[~led.category.isin(STRICT), ["dataset", "config", "category", "n_differ"]].to_string())
