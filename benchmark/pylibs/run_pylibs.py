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
method); declined by the package (memory limit), when a package refuses a configuration by
its own memory policy; out of memory (failed allocation); out of memory (process killed);
timeout; not attempted (the same configuration failed at a smaller size); failed (any other
error, message kept). per_process.csv has one row per attempt, including failed and skipped
ones, with the exit status, the standard error file and the run metadata.

Before any timing, every requested package must import and every input must exist (exit 2
otherwise). An incomplete grid exits 3 and an unexpected failure exits 1. With --append, only
the rerun cells are replaced; all other rows and their metadata are kept, checked, and the
files are written through staging copies.
Results: pylibs/results_pylibs/ (results.csv, per_process.csv, results.md, raw/,
environment.json).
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


MODULES = {"fastmatchit": "fastmatchit", "pymatchit-causal": "pymatchit",
           "cohortmatch": "cohortmatch", "psmpy": "psmpy", "pysmatch": "pysmatch",
           "causalml": "causalml", "match-stream": "match_stream"}
KEY = ["library", "method", "n"]
PKEY = KEY + ["process", "attempt"]


def versions():
    from importlib.metadata import version
    v = {"python": sys.version.split()[0], "platform": platform.platform()}
    for name in MODULES:
        try:
            v[name] = version(name)
        except Exception:
            v[name] = "not installed"
    return v


def preflight(libs, sizes, data_dir):
    """Every requested package must import and every requested input must exist; otherwise
    stop before any timing, naming what is missing (exit code 2)."""
    import importlib
    problems = []
    for lib in libs:
        if lib not in LIB_METHODS:
            problems.append(f"unknown library '{lib}'")
            continue
        try:
            importlib.import_module(MODULES[lib])
        except Exception as e:  # noqa: BLE001
            problems.append(f"{lib}: import of '{MODULES[lib]}' failed ({type(e).__name__}: {e})")
    for n in sizes:
        f = data_dir / f"sim_{n}.csv"
        if not f.exists():
            problems.append(f"input for n={n} missing: {f} (run make_data.py)")
    if problems:
        print("preflight failed:\n  " + "\n  ".join(problems), flush=True)
        sys.exit(2)


def classify(status, msg, err):
    """Outcome of one failed attempt, from the runner status and the worker's standard error.
    A package that refuses a configuration by its own memory policy is distinguished from a
    failed allocation."""
    low = (err or "").lower()
    if status == "timeout":
        return "timeout"
    if "unable to allocate" in low or "memoryerror" in low or "cannot allocate" in low:
        return "out of memory (failed allocation)"
    if "limit" in low and "gb" in low and ("memory_limit" in low or "memory limit" in low
                                          or "dense distance matrix" in low):
        return "declined by the package (memory limit)"
    if status.startswith("out of memory"):
        return "out of memory (process killed)"
    return f"failed: {msg}".strip()[:120]


EXPECTED = ("ok", "timeout", "out of memory", "declined by the package",
            "not supported by the library", "not attempted")


def _read_text(f):
    return pd.read_csv(f, dtype=str, keep_default_na=False)


def _as_text(frame):
    import io
    buf = io.StringIO()
    frame.to_csv(buf, index=False, lineterminator="\n")
    buf.seek(0)
    return pd.read_csv(buf, dtype=str, keep_default_na=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", type=int, nargs="+", default=[1000, 10000, 100000])
    ap.add_argument("--libs", nargs="+", default=list(LIB_METHODS))
    ap.add_argument("--methods", nargs="+", default=None, help="restrict to these methods")
    ap.add_argument("--timeout", type=int, default=600)
    ap.add_argument("--processes", type=int, default=3)
    ap.add_argument("--steady", type=int, default=2)
    ap.add_argument("--r-raw", default=None, help="folder with R results r_<method>_<n>.json")
    ap.add_argument("--out", default=None, help="output folder (default pylibs/results_pylibs)")
    ap.add_argument("--append", action="store_true",
                    help="replace only the rerun cells (library, method, size) in the existing "
                         "results and keep every other row and its metadata unchanged")
    a = ap.parse_args()
    out = pathlib.Path(a.out) if a.out else HERE / "results_pylibs"
    rraw = pathlib.Path(a.r_raw) if a.r_raw else rb.RAW
    preflight(a.libs, a.sizes, rb.DATA)
    (out / "raw").mkdir(parents=True, exist_ok=True)
    env = versions()
    run_date = time.strftime("%Y-%m-%d %H:%M")
    print(json.dumps(env, indent=1), flush=True)
    meta = dict(run_date=run_date, python=env["python"], platform=env["platform"])

    rows, perproc = [], []
    failed = set()
    cells = []
    for n in a.sizes:
        d = pd.read_csv(rb.DATA / f"sim_{n}.csv")
        csv = rb.DATA / f"sim_{n}.csv"
        treat = d["treat"].to_numpy()
        for lib in a.libs:
            for key in LIB_METHODS[lib]:
                if a.methods and key not in a.methods:
                    continue
                cells.append((lib, key, n))
                rec = dict(n=n, library=lib, method=key, library_version=env[lib], **meta)
                if (lib, key) in failed:
                    rec["status"] = "not attempted (failed at a smaller size)"
                    perproc.append(dict(library=lib, method=key, n=n, process=0, attempt=0,
                                        status=rec["status"], library_version=env[lib], **meta))
                    rows.append(rec)
                    continue
                firsts, steadies, r, w0, wdiff, calls_same = [], [], None, None, 0.0, True
                for proc in range(a.processes):
                    f = out / "raw" / f"{lib}_{key}_{n}_p{proc}.json"
                    errf = out / "raw" / f"{lib}_{key}_{n}_p{proc}.stderr.txt"
                    if f.exists():
                        f.unlink()
                    cmd = [sys.executable, str(HERE / "bench_lib.py"), lib, key, str(csv), str(f),
                           str(a.steady)]
                    status, wall, msg, err, _ = rb.run(cmd, a.timeout)
                    errf.write_text(err or "")
                    prow = dict(library=lib, method=key, n=n, process=proc, attempt=1,
                                library_version=env[lib], process_seconds=wall,
                                exit_code=getattr(rb.run, "last_returncode", None),
                                stderr_file=f"raw/{errf.name}", **meta)
                    if status != "ok":
                        prow["status"] = rec["status"] = classify(status, msg, err)
                        perproc.append(prow)
                        failed.add((lib, key))
                        r = None
                        break
                    if not f.exists():
                        prow["status"] = rec["status"] = "failed: worker wrote no result file"
                        perproc.append(prow)
                        r = None
                        break
                    r = json.loads(f.read_text())
                    if r["status"] != "ok":
                        prow["status"] = rec["status"] = r["status"]
                        perproc.append(prow)
                        break
                    firsts.append(r["first_seconds"])
                    if r.get("steady_seconds") is not None:
                        steadies.append(r["steady_seconds"])
                    wp = np.asarray(r["weights"], float)
                    sums = r.get("weights_sha256_calls") or []
                    calls_same &= len(set(sums)) <= 1
                    prow.update(status="ok", first_seconds=r["first_seconds"],
                                steady_seconds=r.get("steady_seconds"),
                                steady_all=" ".join(f"{x:.6g}" for x in r.get("steady_all") or []),
                                n_nonzero_weights=int((wp != 0).sum()),
                                weights_sha256=hashlib.sha256(
                                    json.dumps(r["weights"]).encode()).hexdigest(),
                                weights_sha256_calls=" ".join(sums),
                                same_weights_all_calls=len(set(sums)) <= 1)
                    perproc.append(prow)
                    if w0 is None:
                        w0 = wp
                    else:
                        wdiff = max(wdiff, float(np.abs(wp - w0).max()))
                if r is None or r.get("status") != "ok":
                    rows.append(rec)
                    print(f"n={n:>8} {lib:17s} {key:16s} {rec['status'][:60]}", flush=True)
                    continue
                w = np.asarray(r["weights"], float)
                rec.update(status="ok", processes=len(firsts),
                           first_seconds=float(np.median(firsts)), first_all=firsts,
                           steady_seconds=float(np.median(steadies)) if steadies else np.nan,
                           n_matched=int((w > 0).sum()),
                           n_treated_matched=int(((w > 0) & (treat == 1)).sum()),
                           n_control_matched=int(((w > 0) & (treat == 0)).sum()),
                           max_weight=float(w.max()),
                           max_abs_smd=round(max_abs_smd(d, w), 4),
                           # the reported design is the last process's; the others, and every
                           # timed call within each process, are compared with it
                           same_design_all_processes=bool(wdiff == 0.0),
                           same_design_all_calls=bool(calls_same),
                           max_weight_diff_across_processes=wdiff)
                rf = rraw / f"r_{key}_{n}.json"
                if rf.exists():
                    R = json.loads(rf.read_text())
                    pyrec = {"weights": w, "subclass": r.get("subclass", []),
                             "distance": R.get("distance"), "n_matched": int((w > 0).sum())}
                    rec["vs_R"] = rb.compare(key, pyrec, R, treat)
                    wr = np.asarray(R["weights"], float)
                    rec["same_units_as_R"] = bool(np.array_equal(w > 0, wr > 0))
                    rec["max_abs_weight_diff_vs_R"] = float(np.abs(w - wr).max())
                    if rec["vs_R"].startswith("weights differ") and rec["same_units_as_R"]:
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

    new = pd.DataFrame(rows)
    newp = pd.DataFrame(perproc)
    # completeness: every requested cell has exactly one aggregate row and at least one attempt
    got = set(map(tuple, new[["library", "method", "n"]].itertuples(index=False)))
    missing = [c for c in cells if c not in got]
    if missing or len(new) != len(cells):
        print(f"incomplete grid: {len(new)} rows for {len(cells)} cells; missing {missing}")
        sys.exit(3)
    keys = {(lib, key, str(n)) for lib, key, n in cells}
    # all merging is done on the text of the CSV files, so that kept rows are written back
    # byte for byte (no change of number formats or missing-value spellings)
    new, newp = _as_text(new), _as_text(newp)
    old = oldp = None
    if a.append and (out / "results.csv").exists():
        old = _read_text(out / "results.csv")
        oldp = _read_text(out / "per_process.csv") if (out / "per_process.csv").exists() else None
        keep = ~old[KEY].apply(tuple, axis=1).isin(keys)
        agg = pd.concat([old[keep], new], ignore_index=True)
        if oldp is not None:
            keepp = ~oldp[KEY].apply(tuple, axis=1).isin(keys)
            per = pd.concat([oldp[keepp], newp], ignore_index=True)
        else:
            per = newp
    else:
        agg, per = new, newp
    order = {lib: i for i, lib in enumerate(LIB_METHODS)}
    agg = agg.assign(_o=agg["library"].map(order), _n=agg["n"].astype(int)) \
        .sort_values(["_n", "_o"], kind="stable").drop(columns=["_o", "_n"]).reset_index(drop=True)
    agg, per = agg.fillna(""), per.fillna("")
    # verify before replacing: untouched rows unchanged, one row per cell, an attempt for each
    if old is not None:
        kept = old[~old[KEY].apply(tuple, axis=1).isin(keys)]
        chk = agg.merge(kept, on=KEY, how="inner", suffixes=("", "_old"))
        assert len(chk) == len(kept), "rows of untouched cells were lost"
        for c in kept.columns:
            if c in KEY:
                continue
            a_, b_ = chk[c].astype(str), chk[c + "_old"].astype(str)
            assert (a_ == b_).all(), f"column {c} of an untouched cell changed"
        if oldp is not None:
            keptp = oldp[~oldp[KEY].apply(tuple, axis=1).isin(keys)]
            assert len(per) == len(keptp) + len(newp)
    assert not agg.duplicated(KEY).any(), "duplicate cells"
    have = set(map(tuple, per[KEY].itertuples(index=False)))
    lack = [c for c in map(tuple, agg[KEY].itertuples(index=False)) if c not in have]
    assert not lack, f"cells without an attempt record: {lack[:5]}"
    # environment: keep earlier per-library versions, update only the libraries rerun here
    envf = out / "environment.json"
    envd = json.loads(envf.read_text()) if (a.append and envf.exists()) else {}
    runs = envd.get("runs", [])
    runs.append(dict(date=run_date, libraries=a.libs, sizes=a.sizes, **{
        k: env[k] for k in ("python", "platform")}, versions={k: env[k] for k in a.libs}))
    for lib in a.libs:
        envd[lib] = env[lib]
    envd.update(python=env["python"], platform=env["platform"], runs=runs)
    # write to staging files, then replace
    for name, frame in (("results.csv", agg), ("per_process.csv", per)):
        tmp = out / (name + ".staging")
        frame.to_csv(tmp, index=False, lineterminator="\n")
        back = _read_text(tmp)
        assert back.shape == frame.shape and (back.values == frame.values).all(), \
            f"staging check failed for {name}"
        tmp.replace(out / name)
    envf.write_text(json.dumps(envd, indent=1))
    df = pd.read_csv(out / "results.csv")
    env = envd
    lines = ["# Python matching libraries on the benchmark data", "",
             "Versions: " + ", ".join(f"{k} {env[k]}" for k in LIB_METHODS if k in env),
             f"Machine: {env['platform']}; runs: " + "; ".join(
                 f"{r['date']} ({', '.join(r['libraries'])})" for r in env.get("runs", [])), "",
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
    bad = new[new.status.astype(str).str.startswith("failed")]
    if len(bad):
        print("unexpected failures (exit 1):")
        for r in bad.itertuples():
            print(f"  {r.library} {r.method} n={r.n}: {r.status}")
        sys.exit(1)


if __name__ == "__main__":
    main()
