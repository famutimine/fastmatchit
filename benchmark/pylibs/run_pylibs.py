"""Compare Python matching libraries on the benchmark data (fastmatchit and others).

Usage (from the benchmark folder, after make_data.py; R results from run_benchmark.py):
    python pylibs/run_pylibs.py --r-raw results/raw
    python pylibs/run_pylibs.py --sizes 1000 10000 --libs fastmatchit pymatchit-causal

The same protocol applies to every library: each library, method and size runs in
`--processes` fresh processes with a time limit; in each, the first call and then up to
`--steady` further calls are timed (bench_lib.py). The table reports the median over
processes of the first-call and steady times, the number of matched units, the largest
absolute standardized mean difference after matching, and agreement with R MatchIt.
Outcomes are recorded as: ok; not supported by the library (the adapter has no equivalent
method); failed (an error, message kept); out of memory; timeout; not attempted (the same
configuration failed at a smaller size). Standard error of every worker is kept in raw/.
Results: pylibs/results_pylibs/ (results.csv, results.md, raw/, environment.json).
"""
import argparse
import hashlib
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
    "match-stream": ["nearest", "nearest_caliper", "nearest_ratio2", "nearest_replace",
                     "nearest_exact", "nearest_mahal", "cem"],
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
                      ("cohortmatch", "cohortmatch"), ("psmpy", "psmpy"), ("pysmatch", "pysmatch"), ("causalml", "causalml"),
                      ("match_stream", "match-stream")]:
        try:
            from importlib.metadata import version
            v[name] = version(name)
        except Exception:
            v[name] = "not installed"
    return v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", type=int, nargs="+", default=[1000, 10000, 100000])
    ap.add_argument("--libs", nargs="+", default=list(LIB_METHODS))
    ap.add_argument("--timeout", type=int, default=600)
    ap.add_argument("--processes", type=int, default=3)
    ap.add_argument("--steady", type=int, default=2)
    ap.add_argument("--r-raw", default=None, help="folder with R results r_<method>_<n>.json")
    ap.add_argument("--out", default=None, help="output folder (default pylibs/results_pylibs)")
    ap.add_argument("--append", action="store_true",
                    help="keep earlier results of other libraries in results.csv (rerun only --libs)")
    a = ap.parse_args()
    out = pathlib.Path(a.out) if a.out else HERE / "results_pylibs"
    rraw = pathlib.Path(a.r_raw) if a.r_raw else rb.RAW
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
    perproc = []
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
                    rec["status"] = "not attempted (failed at a smaller size)"
                    rows.append(rec)
                    continue
                firsts, steadies, r, w0, wdiff = [], [], None, None, 0.0
                for proc in range(a.processes):
                    f = out / "raw" / f"{lib}_{key}_{n}_p{proc}.json"
                    cmd = [sys.executable, str(HERE / "bench_lib.py"), lib, key, str(csv), str(f),
                           str(a.steady)]
                    status, wall, msg, err, _ = rb.run(cmd, a.timeout)
                    (out / "raw" / f"{lib}_{key}_{n}_p{proc}.stderr.txt").write_text(err or "")
                    if status != "ok":
                        rec["status"] = {"timeout": "timeout"}.get(status, status if status.startswith(
                            "out of memory") else f"failed: {msg}".strip())[:120]
                        failed.add((lib, key))
                        r = None
                        break
                    r = json.loads(f.read_text())
                    if r["status"] != "ok":
                        rec["status"] = r["status"]
                        break
                    firsts.append(r["first_seconds"])
                    if r.get("steady_seconds") is not None:
                        steadies.append(r["steady_seconds"])
                    wp = np.asarray(r["weights"], float)
                    perproc.append(dict(library=lib, method=key, n=n, process=proc, status="ok",
                                        first_seconds=r["first_seconds"],
                                        steady_seconds=r.get("steady_seconds"),
                                        steady_all=" ".join(f"{x:.6g}" for x in r.get("steady_all") or []),
                                        n_nonzero_weights=int((wp != 0).sum()),
                                        weights_sha256=hashlib.sha256(
                                            json.dumps(r["weights"]).encode()).hexdigest()))
                    if w0 is None:
                        w0 = wp
                    else:
                        wdiff = max(wdiff, float(np.abs(wp - w0).max()))
                if r is None or r.get("status") != "ok":
                    rows.append(rec)
                    print(f"n={n:>8} {lib:17s} {key:16s} {rec['status'][:60]}", flush=True)
                    pd.DataFrame(rows).to_csv(out / "results.csv", index=False, lineterminator="\n")
                    continue
                if True:
                    w = np.asarray(r["weights"], float)
                    rec.update(status="ok", processes=len(firsts),
                               first_seconds=float(np.median(firsts)), first_all=firsts,
                               steady_seconds=float(np.median(steadies)) if steadies else np.nan,
                               n_matched=int((w > 0).sum()),
                               n_treated_matched=int(((w > 0) & (treat == 1)).sum()),
                               n_control_matched=int(((w > 0) & (treat == 0)).sum()),
                               max_weight=float(w.max()),
                               max_abs_smd=round(max_abs_smd(d, w), 4),
                               # the reported design is the last process's; the others are
                               # compared with it here
                               same_design_all_processes=bool(wdiff == 0.0),
                               max_weight_diff_across_processes=wdiff)
                    rf = rraw / f"r_{key}_{n}.json"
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
                      f"{rec.get('first_seconds', float('nan')):9.3f}s  maxSMD={rec.get('max_abs_smd', '')}  "
                      f"{rec.get('vs_R', '')}", flush=True)
                pd.DataFrame(rows).to_csv(out / "results.csv", index=False, lineterminator="\n")
                pd.DataFrame(perproc).to_csv(out / "per_process.csv", index=False, lineterminator="\n")

    order = {lib: i for i, lib in enumerate(LIB_METHODS)}
    df = pd.DataFrame(rows)
    df = df.assign(_o=df["library"].map(order)).sort_values(["n", "_o"], kind="stable").drop(columns="_o")
    lines = ["# Python matching libraries on the benchmark data", "",
             "Versions: " + ", ".join(f"{k} {v}" for k, v in env.items() if k not in ("date", "platform")),
             f"Machine: {env['platform']}; date {env['date']}", "",
             "First and steady: median over fresh processes of the first matching call and of the "
             "later calls in the same process, including propensity score estimation (import and "
             "data loading excluded). Max |SMD|: largest absolute standardized mean difference over "
             "covariates after matching. vs R: agreement with R MatchIt on the same data and settings.", "",
             "| n | library | method | first (s) | steady (s) | matched | max abs SMD | same units as R | vs R MatchIt |",
             "|---|---|---|---|---|---|---|---|---|"]
    for r in df.to_dict("records"):
        sec = (f"{r['first_seconds']:.3f} | " + (f"{r['steady_seconds']:.3f}" if pd.notna(r.get('steady_seconds')) else "")) \
            if r.get("status") == "ok" else r.get("status", "") + " | "
        nm = f"{int(r['n_matched']):,}" if r.get("status") == "ok" else ""
        sm = f"{r['max_abs_smd']:.3f}" if r.get("status") == "ok" else ""
        su = {True: "yes", False: "no"}.get(r.get("same_units_as_R"), "")
        lines.append(f"| {int(r['n']):,} | {r['library']} | {r['method']} | {sec} | {nm} | {sm} | {su} | "
                     f"{r.get('vs_R', '') if isinstance(r.get('vs_R'), str) else ''} |")
    (out / "results.md").write_text("\n".join(lines) + "\n")
    print("\nWrote", out / "results.md")


if __name__ == "__main__":
    main()
