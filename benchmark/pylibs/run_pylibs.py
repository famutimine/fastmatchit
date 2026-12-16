"""Compare Python matching libraries on the benchmark data (fastmatchit and others).

Usage (from the benchmark folder, after run_benchmark.py so data/ and results/raw/ exist):
    python pylibs/run_pylibs.py
    python pylibs/run_pylibs.py --sizes 1000 10000 --libs fastmatchit pymatchit-causal

Each library, method and size runs in its own process with a time limit (default 900 s).
For every run it records the time, the number of matched units, the largest absolute
standardized mean difference after matching, and whether the match is identical to R MatchIt
(same matching weights; for optimal and full matching, the total distance relative to R).
Results: pylibs/results_pylibs/ (results.csv, results.md, raw/).
"""
import argparse
import json
import pathlib
import platform
import sys
import time

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH))
import run_benchmark as rb  # noqa: E402

LIB_METHODS = {
    "fastmatchit": ["nearest", "nearest_caliper", "nearest_ratio2", "nearest_replace",
                    "nearest_exact", "nearest_mahal", "optimal", "full", "subclass", "cem"],
    "pymatchit-causal": ["nearest", "nearest_caliper", "nearest_ratio2", "nearest_replace",
                         "nearest_exact", "nearest_mahal", "optimal", "full", "subclass", "cem"],
    "cohortmatch": ["nearest", "nearest_caliper", "nearest_ratio2", "nearest_replace",
                    "nearest_exact", "nearest_mahal", "optimal", "subclass", "cem"],
    "psmpy": ["nearest", "nearest_replace"],
    "pysmatch": ["nearest", "nearest_replace"],
    "causalml": ["nearest", "nearest_ratio2", "nearest_replace"],
}
COVS = ["x1", "x2", "x3", "x4", "x5", "x6", "b1"]


def max_abs_smd(d, w):
    """Largest |SMD| over covariates (factor levels as dummies), ATT-style: the denominator is
    the standard deviation in the full treated group, as in MatchIt's default."""
    X = pd.get_dummies(d[COVS + ["cat"]], columns=["cat"], dtype=float)
    t = d["treat"].to_numpy() == 1
    out = 0.0
    for c in X.columns:
        x = X[c].to_numpy()
        sd = x[t].std(ddof=1)
        if sd == 0:
            continue
        m1 = np.average(x[t & (w > 0)], weights=w[t & (w > 0)])
        m0 = np.average(x[~t & (w > 0)], weights=w[~t & (w > 0)])
        out = max(out, abs(m1 - m0) / sd)
    return out


def versions():
    v = {"python": sys.version.split()[0], "platform": platform.platform()}
    for mod, name in [("fastmatchit", "fastmatchit"), ("pymatchit", "pymatchit-causal"),
                      ("cohortmatch", "cohortmatch"), ("psmpy", "psmpy"), ("pysmatch", "pysmatch"), ("causalml", "causalml")]:
        try:
            from importlib.metadata import version
            v[name] = version(name)
        except Exception:
            v[name] = "not installed"
    return v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", type=int, nargs="+", default=[1000, 10000, 100000, 1000000])
    ap.add_argument("--libs", nargs="+", default=list(LIB_METHODS))
    ap.add_argument("--timeout", type=int, default=900)
    ap.add_argument("--repeats", type=int, default=1)
    ap.add_argument("--append", action="store_true",
                    help="keep earlier results of other libraries in results.csv (rerun only --libs)")
    a = ap.parse_args()
    out = HERE / "results_pylibs"
    (out / "raw").mkdir(parents=True, exist_ok=True)
    env = versions()
    env["date"] = time.strftime("%Y-%m-%d %H:%M")
    (out / "environment.json").write_text(json.dumps(env, indent=1))
    print(json.dumps(env, indent=1), flush=True)

    rows = []
    if a.append and (out / "results.csv").exists():
        rows = [r for r in pd.read_csv(out / "results.csv").to_dict("records")
                if r["library"] not in a.libs]
        if (out / "environment.json").exists():
            old = json.loads((out / "environment.json").read_text())
            env = {**old, **{k: v for k, v in env.items() if k in a.libs or k in ("date",)}}
            (out / "environment.json").write_text(json.dumps(env, indent=1))
    failed = set()
    for n in a.sizes:
        csv = rb.DATA / f"sim_{n}.csv"
        if not csv.exists():
            print(f"missing {csv}: run run_benchmark.py first")
            continue
        d = pd.read_csv(csv)
        treat = d["treat"].to_numpy()
        for lib in a.libs:
            for key in LIB_METHODS[lib]:
                rec = dict(n=n, library=lib, method=key)
                if (lib, key) in failed:
                    rec["status"] = "not run (failed at smaller n)"
                    rows.append(rec)
                    continue
                f = out / "raw" / f"{lib}_{key}_{n}.json"
                cmd = [sys.executable, str(HERE / "bench_lib.py"), lib, key, str(csv), str(f),
                       str(a.repeats)]
                status, wall, msg = rb.run(cmd, a.timeout)
                if status != "ok":
                    rec["status"] = f"{status} {msg}".strip()[:80]
                    failed.add((lib, key))
                else:
                    r = json.loads(f.read_text())
                    if r["status"] != "ok":
                        rec["status"] = r["status"]
                        rows.append(rec)
                        continue
                    w = np.asarray(r["weights"], float)
                    rec.update(status="ok", seconds=r["seconds"], n_matched=int((w > 0).sum()),
                               max_abs_smd=round(max_abs_smd(d, w), 4))
                    rf = rb.RAW / f"r_{key}_{n}.json"
                    if rf.exists():
                        R = json.loads(rf.read_text())
                        pyrec = {"weights": w, "subclass": r.get("subclass", []),
                                 "distance": R.get("distance"), "n_matched": int((w > 0).sum())}
                        rec["vs_R"] = rb.compare(key, pyrec, R, treat)
                        wr = np.asarray(R["weights"], float)
                        rec["same_units_as_R"] = bool(np.array_equal(w > 0, wr > 0))
                        if rec["vs_R"].startswith("weights differ") and rec["same_units_as_R"]:
                            # same matched units: are the weights equal up to one constant factor
                            # per treatment group (a different normalization of control weights)?
                            prop = True
                            for g in (0, 1):
                                msk = (treat == g) & (wr > 0)
                                q = w[msk] / wr[msk]
                                prop &= bool(len(q) == 0 or np.ptp(q) < 1e-8 * max(1.0, abs(q).max()))
                            if prop:
                                rec["vs_R"] = "same weights up to a constant per group"
                    else:
                        rec["vs_R"] = "no R result"
                rows.append(rec)
                print(f"n={n:>8} {lib:17s} {key:16s} {rec['status'][:30]:30s} "
                      f"{rec.get('seconds', float('nan')):9.3f}s  maxSMD={rec.get('max_abs_smd', '')}  "
                      f"{rec.get('vs_R', '')}", flush=True)
                pd.DataFrame(rows).to_csv(out / "results.csv", index=False, lineterminator="\n")

    order = {lib: i for i, lib in enumerate(LIB_METHODS)}
    df = pd.DataFrame(rows)
    df = df.assign(_o=df["library"].map(order)).sort_values(["n", "_o"], kind="stable").drop(columns="_o")
    lines = ["# Python matching libraries on the benchmark data", "",
             "Versions: " + ", ".join(f"{k} {v}" for k, v in env.items() if k not in ("date", "platform")),
             f"Machine: {env['platform']}; date {env['date']}", "",
             "Seconds for one matching call including propensity score estimation (data loading "
             "excluded). Max |SMD|: largest absolute standardized mean difference over covariates "
             "after matching. vs R: agreement with R MatchIt on the same data and settings.", "",
             "| n | library | method | seconds | matched | max abs SMD | same units as R | vs R MatchIt |",
             "|---|---|---|---|---|---|---|---|"]
    for r in df.to_dict("records"):
        sec = f"{r['seconds']:.3f}" if r.get("status") == "ok" else r.get("status", "")
        nm = f"{int(r['n_matched']):,}" if r.get("status") == "ok" else ""
        sm = f"{r['max_abs_smd']:.3f}" if r.get("status") == "ok" else ""
        su = {True: "yes", False: "no"}.get(r.get("same_units_as_R"), "")
        lines.append(f"| {int(r['n']):,} | {r['library']} | {r['method']} | {sec} | {nm} | {sm} | {su} | "
                     f"{r.get('vs_R', '') if isinstance(r.get('vs_R'), str) else ''} |")
    (out / "results.md").write_text("\n".join(lines) + "\n")
    print("\nWrote", out / "results.md")


if __name__ == "__main__":
    main()
