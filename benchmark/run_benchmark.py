"""R MatchIt vs fastmatchit benchmark.

Usage:
    python run_benchmark.py                       # default sizes and methods
    python run_benchmark.py --sizes 1000 10000 --methods nearest optimal
    python run_benchmark.py --rscript "C:/Program Files/R/R-4.4.2/bin/Rscript.exe"
    python run_benchmark.py --threads 1 --results results_1thread --r-repeats 3

Every run happens in its own process with a time limit, so an R run that runs out of
memory or takes too long is recorded as such and does not stop the benchmark. Once a
method fails or times out at one size, larger sizes are skipped for that library.
Writes results/results.csv, results/results.md, results/speed.png and results/environment.json.
"""
import argparse
import glob
import json
import os
import pathlib
import platform
import shutil
import signal
import subprocess
import sys
import time

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).parent.resolve()
DATA = HERE / "data"
RES = HERE / "results"
RAW = RES / "raw"
SPEC = json.loads((HERE / "methods.json").read_text())
EXACT_PARITY = {"nearest", "nearest_caliper", "nearest_ratio2", "nearest_replace", "nearest_exact",
                "nearest_mahal", "subclass", "cem", "summary"}


def find_rscript(user):
    if user:
        return user
    p = shutil.which("Rscript")
    if p:
        return p
    cands = sorted(glob.glob(r"C:\Program Files\R\R-*\bin\Rscript.exe"))
    return cands[-1] if cands else None


def _kill_tree(p):
    """Stop a process and its children. On Windows, Rscript.exe starts Rterm.exe as a child,
    and killing Rscript.exe alone leaves R running."""
    if os.name == "nt":
        subprocess.run(["taskkill", "/F", "/T", "/PID", str(p.pid)], capture_output=True)
    else:
        try:
            os.killpg(p.pid, signal.SIGKILL)
        except Exception:
            p.kill()


THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
               "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "NUMBA_NUM_THREADS")
CHILD_ENV = None  # environment for child processes; set by --threads


def set_results_dir(name):
    """Write results to benchmark/<name> instead of benchmark/results."""
    global RES, RAW
    RES = HERE / name
    RAW = RES / "raw"


def thread_env(n):
    """Environment that limits numeric libraries (BLAS, OpenMP, Numba) to n threads; n=0: default."""
    e = dict(os.environ)
    if n and n > 0:
        for v in THREAD_VARS:
            e[v] = str(n)
    return e


def run(cmd, timeout):
    t0 = time.time()
    kw = {} if os.name == "nt" else {"start_new_session": True}
    if CHILD_ENV is not None:
        kw["env"] = CHILD_ENV
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, **kw)
    try:
        out, err = p.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        _kill_tree(p)
        try:
            p.communicate(timeout=60)
        except subprocess.TimeoutExpired:
            pass
        return "timeout", time.time() - t0, ""
    if p.returncode != 0:
        lines = (err or out or "").strip().splitlines()
        msg = lines[-1] if lines else f"exit code {p.returncode}"
        low = (err or "").lower()
        if "cannot allocate" in low or "memory" in low or p.returncode in (-9, 137, 3221225477):
            return "out of memory", time.time() - t0, msg
        return "error", time.time() - t0, msg[:200]
    return "ok", time.time() - t0, ""


def cost(sub, x, t):
    sub = np.array([-1 if v is None else v for v in sub], float)
    ok = sub > 0
    if not ok.any():
        return np.nan
    o = np.argsort(sub[ok], kind="stable")
    s, xx, tt = sub[ok][o], x[ok][o], t[ok][o]
    tot = 0.0
    starts = np.r_[0, np.nonzero(np.diff(s))[0] + 1, len(s)]
    for a, b in zip(starts[:-1], starts[1:]):
        x1, x0 = xx[a:b][tt[a:b] == 1], xx[a:b][tt[a:b] == 0]
        if len(x1) * len(x0) > 2e6:
            return np.nan
        tot += np.abs(x1[:, None] - x0[None, :]).sum()
    return tot


def compare(key, py, r, treat):
    if py is None or r is None:
        return ""
    wp, wr = np.asarray(py["weights"], float), np.asarray(r["weights"], float)
    if key in ("optimal", "full"):
        x = np.asarray(py["distance"], float)
        cp, cr = cost(py.get("subclass", []), x, treat), cost(r.get("subclass", []), x, treat)
        if np.isfinite(cp) and np.isfinite(cr):
            return f"total distance py/R = {cp / cr:.6f}"
        return "matched py/R = %d/%d" % (py["n_matched"], r["n_matched"])
    d = np.abs(wp - wr).max()
    if d < 1e-8:
        return "identical weights"
    return f"weights differ (max {d:.2g}, {int((np.abs(wp - wr) > 1e-8).sum())} units)"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", type=int, nargs="+", default=[1000, 10000, 100000, 500000, 1000000])
    ap.add_argument("--methods", nargs="+", default=list(SPEC["methods"]))
    ap.add_argument("--timeout", type=int, default=900, help="seconds per single run")
    ap.add_argument("--repeats", type=int, default=3, help="Python repeats (median reported)")
    ap.add_argument("--rscript", default=None)
    ap.add_argument("--skip-r", action="store_true")
    ap.add_argument("--reuse-r", action="store_true",
                    help="keep the R MatchIt results of the previous run (results.csv and raw/r_*.json) "
                         "and rerun fastmatchit only")
    ap.add_argument("--threads", type=int, default=0,
                    help="limit BLAS, OpenMP and Numba to this many threads in every run (0: default)")
    ap.add_argument("--results", default="results", help="output folder inside benchmark/")
    ap.add_argument("--r-repeats", type=int, default=1,
                    help="R runs per cell up to --r-repeat-max-n (median reported); 1 above it")
    ap.add_argument("--r-repeat-max-n", type=int, default=100000)
    ap.add_argument("--reuse-r-from", default=None,
                    help="folder inside benchmark/ whose R results are reused for n > --reuse-r-above")
    ap.add_argument("--reuse-r-above", type=int, default=0)
    a = ap.parse_args()
    global CHILD_ENV
    set_results_dir(a.results)
    CHILD_ENV = thread_env(a.threads)
    reuse_dir = HERE / a.reuse_r_from if a.reuse_r_from else None
    prev_rows, prev_env = {}, {}
    if reuse_dir is not None:
        for r in pd.read_csv(reuse_dir / "results.csv").to_dict("records"):
            prev_rows[(int(r["n"]), r["method"])] = r
        if (reuse_dir / "environment.json").exists():
            prev_env = json.loads((reuse_dir / "environment.json").read_text())
    if a.reuse_r:
        if not (RES / "results.csv").exists():
            print("--reuse-r needs results/results.csv from a previous run")
            sys.exit(1)
        import shutil as _sh
        stamp = time.strftime("%Y%m%d_%H%M")
        _sh.copytree(RES, HERE / f"results_before_{stamp}", ignore=_sh.ignore_patterns("results_before_*"))
        for r in pd.read_csv(RES / "results.csv").to_dict("records"):
            prev_rows[(int(r["n"]), r["method"])] = r
        if (RES / "environment.json").exists():
            prev_env = json.loads((RES / "environment.json").read_text())
        a.skip_r = True
    RAW.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, str(HERE / "make_data.py"), str(DATA)] + [str(s) for s in a.sizes], check=True)
    rscript = None if a.skip_r else find_rscript(a.rscript)
    if not a.skip_r and not rscript:
        print("Rscript not found: pass --rscript or use --skip-r")
        sys.exit(1)
    env = dict(platform=platform.platform(), processor=platform.processor(), cpu_count=os.cpu_count(),
               python=sys.version.split()[0], date=time.strftime("%Y-%m-%d %H:%M"),
               threads=a.threads or "default (all)", python_repeats=a.repeats,
               r_repeats=f"{a.r_repeats} up to n = {a.r_repeat_max_n:,}, 1 above")
    if platform.system() == "Windows":
        try:
            cpu = subprocess.run(["powershell", "-NoProfile", "-Command",
                                  "(Get-CimInstance Win32_Processor).Name"],
                                 capture_output=True, text=True, timeout=60).stdout.strip()
            if cpu:
                env["processor"] = cpu
        except Exception:
            pass
    elif not env["processor"] or env["processor"] in ("x86_64", "aarch64", "arm"):
        try:
            for line in open("/proc/cpuinfo"):
                if line.startswith("model name"):
                    env["processor"] = line.split(":", 1)[1].strip()
                    break
        except Exception:
            pass
    try:
        import psutil
        env["ram_gb"] = round(psutil.virtual_memory().total / 1e9, 1)
        env["physical_cores"] = psutil.cpu_count(logical=False)
    except ImportError:
        pass
    import fastmatchit, numba, numpy, scipy
    env.update(fastmatchit=fastmatchit.__version__, numba=numba.__version__, numpy=numpy.__version__,
               scipy=scipy.__version__)
    if a.reuse_r or reuse_dir is not None:
        for k in ("R", "MatchIt", "optmatch"):
            if k in prev_env:
                env[k] = prev_env[k]
        above = f" for n > {a.reuse_r_above:,}" if reuse_dir is not None else ""
        env["r_results_from"] = f"run of {prev_env.get('date', 'unknown date')}{above}"
    if rscript:
        v = subprocess.run([rscript, "-e", "cat(R.version.string, as.character(packageVersion('MatchIt')), "
                            "as.character(packageVersion('optmatch')), sep='|')"], capture_output=True, text=True)
        parts = v.stdout.strip().split("|")
        if len(parts) == 3:
            env.update(R=parts[0], MatchIt=parts[1], optmatch=parts[2])
    (RES / "environment.json").write_text(json.dumps(env, indent=2))
    print(json.dumps(env, indent=2))

    rows = []
    failed = {"py": set(), "r": set()}
    for n in a.sizes:
        csv = DATA / f"sim_{n}.csv"
        treat = pd.read_csv(csv, usecols=["treat"])["treat"].values
        for key in a.methods:
            rec = dict(n=n, method=key)
            results = {}
            for lib in ("py", "r"):
                reuse_here = a.reuse_r or (reuse_dir is not None and n > a.reuse_r_above)
                if lib == "r" and reuse_here:
                    pr = prev_rows.get((n, key), {})
                    rec["r_status"] = pr.get("r_status", "skipped")
                    if rec["r_status"] == "ok":
                        rec["r_seconds"] = pr["r_seconds"]
                        rec["r_matched"] = pr.get("r_matched")
                        rf = (reuse_dir / "raw" if reuse_dir is not None else RAW) / f"r_{key}_{n}.json"
                        if rf.exists():
                            results["r"] = json.loads(rf.read_text())
                    continue
                if lib == "r" and not rscript:
                    rec["r_status"] = "skipped"
                    continue
                if key in failed[lib]:
                    rec[f"{lib}_status"] = "not run (failed at smaller n)"
                    continue
                out = RAW / f"{lib}_{key}_{n}.json"
                if lib == "py":
                    cmd = [sys.executable, str(HERE / "bench_py.py"), str(csv), key, str(out), str(a.repeats)]
                    reps = 1
                else:
                    cmd = [rscript, str(HERE / "bench_r.R"), str(csv), key, str(out)]
                    reps = a.r_repeats if n <= a.r_repeat_max_n else 1
                secs = []
                for _ in range(reps):
                    status, wall, msg = run(cmd, a.timeout)
                    if status != "ok":
                        break
                    res = json.loads(out.read_text())
                    secs.append(res["seconds"])
                rec[f"{lib}_status"] = status if status == "ok" else f"{status} {msg}".strip()
                if status == "ok":
                    if lib == "r":
                        res["all_seconds"] = secs
                        res["seconds"] = float(np.median(secs))
                    rec[f"{lib}_seconds"] = res["seconds"]
                    rec[f"{lib}_all_seconds"] = " ".join(f"{v:.4f}" for v in res.get("all_seconds", secs))
                    if lib == "py" and "first_call_seconds" in res:
                        rec["py_first_call_seconds"] = res["first_call_seconds"]
                    rec[f"{lib}_matched"] = res["n_matched"]
                    results[lib] = res
                else:
                    failed[lib].add(key)
            if "py_seconds" in rec and "r_seconds" in rec:
                rec["speedup"] = rec["r_seconds"] / max(rec["py_seconds"], 1e-9)
            rec["agreement"] = compare(key, results.get("py"), results.get("r"), treat)
            rows.append(rec)
            print(f"n={n:>8} {key:16s} py={rec.get('py_seconds', float('nan')):9.3f}s "
                  f"R={rec.get('r_seconds', float('nan')):9.3f}s  {rec.get('r_status', '')[:40]:40s} {rec['agreement']}",
                  flush=True)
            pd.DataFrame(rows).to_csv(RES / "results.csv", index=False)
    df = pd.DataFrame(rows)
    write_report(df, env)


def fmt_s(v):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return ""
    return f"{v:.3f}" if v < 10 else f"{v:.1f}"


def write_report(df, env):
    lines = ["# fastmatchit vs R MatchIt: speed and agreement", "",
             f"Machine: {env.get('processor') or env.get('platform')}, {env.get('cpu_count')} logical cores"
             + (f", {env['ram_gb']} GB RAM" if "ram_gb" in env else "") + f"; {env.get('platform')}",
             f"Software: fastmatchit {env.get('fastmatchit')}, Python {env.get('python')}, numba {env.get('numba')}; "
             f"{env.get('R', 'R not run')}, MatchIt {env.get('MatchIt', '')}, optmatch {env.get('optmatch', '')}",
             f"Date: {env.get('date')}"
             + (f"; R MatchIt results reused from the {env['r_results_from']}" if env.get("r_results_from") else ""),
             "",
             f"Threads: {env.get('threads')}. Python runs per cell: {env.get('python_repeats')} (median); "
             f"R runs per cell: {env.get('r_repeats')} (median).", "",
             "Times are seconds for one `matchit()` call, including propensity score estimation "
             "(the `summary` row times `summary()` alone). Python times are the median of repeated runs "
             "after a warm-up that compiles the Numba kernels. Data loading is excluded.", "",
             "| n | method | fastmatchit (s) | R MatchIt (s) | speedup | agreement |", "|---|---|---|---|---|---|"]
    for _, r in df.iterrows():
        rs = fmt_s(r.get("r_seconds")) if r.get("r_status") == "ok" else str(r.get("r_status", ""))
        ps = fmt_s(r.get("py_seconds")) if r.get("py_status") == "ok" else str(r.get("py_status", ""))
        sp = f"{r['speedup']:.0f}x" if isinstance(r.get("speedup"), float) and np.isfinite(r["speedup"]) else ""
        lines.append(f"| {int(r['n']):,} | {r['method']} | {ps} | {rs} | {sp} | {r.get('agreement', '') or ''} |")
    (RES / "results.md").write_text("\n".join(lines) + "\n")
    try:
        from plot_speed import plot_speed
        rr = RES / "r_rerun.csv"
        if not rr.exists() and (HERE / "results" / "r_rerun.csv").exists():
            rr = HERE / "results" / "r_rerun.csv"
        plot_speed(df, pd.read_csv(rr) if rr.exists() else None,
                   path_png=RES / "speed.png", path_pdf=RES / "speed.pdf")
    except Exception as e:  # plotting is optional
        print("plot skipped:", e)
    print("\nWrote", RES / "results.md")


if __name__ == "__main__":
    main()
