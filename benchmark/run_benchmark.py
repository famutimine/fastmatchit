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
DATA = HERE / "data_v2"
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


THREAD_VARS = ("FASTMATCHIT_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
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


def run(cmd, timeout, progress=None):
    """Run one worker process. Returns (status, process wall seconds, message, stderr,
    seconds the timed call had run when the process was stopped, or None)."""
    t0 = time.time()
    kw = {} if os.name == "nt" else {"start_new_session": True}
    if CHILD_ENV is not None:
        kw["env"] = CHILD_ENV
    if progress is not None and pathlib.Path(progress).exists():
        pathlib.Path(progress).unlink()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, **kw)
    run.last_returncode = None
    try:
        out, err = p.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        stop = time.time()
        _kill_tree(p)
        try:
            out, err = p.communicate(timeout=60)
        except subprocess.TimeoutExpired:
            out, err = "", ""
        ran = None
        if progress is not None and pathlib.Path(progress).exists():
            try:
                ran = stop - json.loads(pathlib.Path(progress).read_text())["call_start"]
            except Exception:
                ran = None
        return "timeout", stop - t0, "", err or "", ran
    run.last_returncode = p.returncode
    if p.returncode != 0:
        lines = (err or out or "").strip().splitlines()
        msg = lines[-1] if lines else f"exit code {p.returncode}"
        low = (err or "").lower()
        if "cannot allocate" in low or "memory" in low or p.returncode in (-9, 137, 3221225477):
            return "out of memory", time.time() - t0, msg, err or "", None
        return "error", time.time() - t0, msg[:200], err or "", None
    return "ok", time.time() - t0, "", err or "", None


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
    if key.startswith(("optimal", "full")):
        x = np.asarray(py["distance"], float)
        cp, cr = cost(py.get("subclass", []), x, treat), cost(r.get("subclass", []), x, treat)
        same_n = py["n_matched"] == r["n_matched"]
        if np.isfinite(cp) and np.isfinite(cr) and same_n:
            return f"total distance py/R = {cp / cr:.6f}"
        return "matched py/R = %d/%d" % (py["n_matched"], r["n_matched"])
    d = np.abs(wp - wr).max()
    if d < 1e-8:
        return "identical weights"
    return f"weights differ (max {d:.2g}, {int((np.abs(wp - wr) > 1e-8).sum())} units)"


def recompute(results_dir):
    """Recompute the agreement column of an existing results folder from its raw files."""
    res = HERE / results_dir
    df = pd.read_csv(res / "results.csv")
    for i, row in df.iterrows():
        n, key = int(row["n"]), row["method"]
        py = res / "raw" / f"py_{key}_{n}.json"
        r = res / "raw" / f"r_{key}_{n}.json"
        if not py.exists() or not r.exists():
            continue
        treat = pd.read_csv(DATA / f"sim_{n}.csv", usecols=["treat"])["treat"].values
        df.loc[i, "agreement"] = compare(key, json.loads(py.read_text()), json.loads(r.read_text()), treat)
    df.to_csv(res / "results.csv", index=False)
    return df


def main():
    if len(sys.argv) > 2 and sys.argv[1] == "--recompute":
        recompute(sys.argv[2])
        return
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", type=int, nargs="+", default=[1000, 10000, 100000, 500000, 1000000])
    ap.add_argument("--methods", nargs="+", default=list(SPEC["methods"]))
    ap.add_argument("--timeout", type=int, default=900, help="seconds per single run")
    ap.add_argument("--repeats", type=int, default=3,
                    help="fresh processes per cell and package (R: 1 above --r-repeat-max-n)")
    ap.add_argument("--steady", type=int, default=2, help="steady-state calls per process")
    ap.add_argument("--seed", type=int, default=2026, help="seed for the randomized order")
    ap.add_argument("--rscript", default=None)
    ap.add_argument("--skip-r", action="store_true")
    ap.add_argument("--reuse-r", action="store_true",
                    help="keep the R MatchIt results of the previous run (results.csv and raw/r_*.json) "
                         "and rerun fastmatchit only")
    ap.add_argument("--threads", type=int, default=0,
                    help="limit BLAS, OpenMP and Numba to this many threads in every run (0: default)")
    ap.add_argument("--results", default="results", help="output folder inside benchmark/")
    ap.add_argument("--r-repeats", type=int, default=3,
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
               threads_requested=a.threads or "default (all logical CPUs)",
               protocol=(f"{a.repeats} fresh processes per cell and package (R: 1 above "
                         f"n = {a.r_repeat_max_n:,}); per process one first call and {a.steady} "
                         "steady-state calls (R above that size: first call only); calls under "
                         "0.1 s batched; randomized method order and package order"))
    try:
        from threadpoolctl import threadpool_info
        env["python_thread_pools"] = threadpool_info()
    except Exception as e:
        env["python_thread_pools"] = f"threadpoolctl unavailable: {e}"
    try:
        import numba
        env["numba_threading_layer_config"] = numba.config.THREADING_LAYER
        env["numba_num_threads"] = numba.config.NUMBA_NUM_THREADS
    except Exception:
        pass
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
        si = subprocess.run([rscript, "-e", "suppressMessages(library(MatchIt)); print(sessionInfo())"],
                            capture_output=True, text=True)
        env["r_sessionInfo"] = si.stdout
    (RES / "environment.json").write_text(json.dumps(env, indent=2))
    print(json.dumps(env, indent=2))

    rows = []
    failed = {"py": set(), "r": set()}
    rng = np.random.default_rng(a.seed)
    import hashlib
    env["data_sha256"] = {}
    for n in a.sizes:
        csv = DATA / f"sim_{n}.csv"
        env["data_sha256"][csv.name] = hashlib.sha256(csv.read_bytes()).hexdigest()
    (RES / "environment.json").write_text(json.dumps(env, indent=2))
    for n in a.sizes:
        csv = DATA / f"sim_{n}.csv"
        treat = pd.read_csv(csv, usecols=["treat"])["treat"].values
        keys = [a.methods[i] for i in rng.permutation(len(a.methods))]   # randomized block order
        for key in keys:
            rec = dict(n=n, method=key)
            results = {}
            obs = {"py": [], "r": []}
            reuse_here = (a.reuse_r or (reuse_dir is not None and n > a.reuse_r_above)) and \
                (n, key) in prev_rows
            if reuse_here or a.skip_r or not rscript:
                pr = prev_rows.get((n, key), {}) if reuse_here else {}
                rec["r_status"] = pr.get("r_status", "skipped") if reuse_here else "skipped"
                if reuse_here:
                    prev_src = pr.get("r_source")
                    if isinstance(prev_src, str) and prev_src and prev_src != "this run":
                        rec["r_source"] = prev_src
                    else:
                        rec["r_source"] = f"reused: {prev_env.get('date', env.get('r_results_from', 'earlier run'))}"
                    for c in ("r_first_seconds", "r_steady_seconds", "r_first_all", "r_steady_all",
                              "r_cpu_ratio", "r_process_seconds", "r_matched", "r_censored_call_seconds"):
                        if c in pr and pd.notna(pr[c]):
                            rec[c] = pr[c]
                    if "r_first_seconds" not in rec and pr.get("r_status") == "ok":
                        rec["r_first_seconds"] = pr.get("r_seconds")       # older runs: one call
                    rf = (reuse_dir / "raw" if reuse_dir is not None else RAW) / f"r_{key}_{n}.json"
                    if rf.exists() and pr.get("r_status") == "ok":
                        results["r"] = json.loads(rf.read_text())
            plan = []
            for rep in range(a.repeats):
                libs = ["py", "r"] if rng.random() < 0.5 else ["r", "py"]
                for lib in libs:
                    if lib == "r" and ("r_status" in rec or (rep > 0 and n > a.r_repeat_max_n)):
                        continue
                    plan.append(lib)
            for lib in plan:
                if key in failed[lib]:
                    rec[f"{lib}_status"] = rec.get(f"{lib}_status") or "not run (failed at smaller n)"
                    continue
                if rec.get(f"{lib}_status", "ok") != "ok":
                    continue
                out = RAW / f"{lib}_{key}_{n}.json"
                steady = a.steady if (lib == "py" or n <= a.r_repeat_max_n) else 0
                if lib == "py":
                    cmd = [sys.executable, str(HERE / "bench_py.py"), str(csv), key, str(out), str(steady)]
                else:
                    cmd = [rscript, str(HERE / "bench_r.R"), str(csv), key, str(out), str(steady)]
                status, wall, msg, err, ran = run(cmd, a.timeout, progress=str(out) + ".progress")
                if status != "ok":
                    rec[f"{lib}_status"] = f"{status} {msg}".strip()
                    if ran is not None:
                        rec[f"{lib}_censored_call_seconds"] = ran
                    (RAW / f"{lib}_{key}_{n}.stderr.txt").write_text(err or "")
                    failed[lib].add(key)
                    continue
                res = json.loads(out.read_text())
                res["process_seconds"] = wall
                obs[lib].append(res)
                rec[f"{lib}_status"] = "ok"
                results[lib] = res
            for lib in ("py", "r"):
                o = obs[lib]
                if not o:
                    continue
                first = [r["first_seconds"] for r in o]
                st = [v for r in o for v in r.get("steady_seconds", [])]
                cpu = [r["first_cpu"] / r["first_seconds"] for r in o if r["first_seconds"] > 0]
                rec[f"{lib}_first_seconds"] = float(np.median(first))
                rec[f"{lib}_first_all"] = " ".join(f"{v:.4f}" for v in first)
                if st:
                    rec[f"{lib}_steady_seconds"] = float(np.median(st))
                    rec[f"{lib}_steady_all"] = " ".join(f"{v:.4f}" for v in st)
                rec[f"{lib}_cpu_ratio"] = float(np.median(cpu)) if cpu else np.nan
                rec[f"{lib}_process_seconds"] = float(np.median([r["process_seconds"] for r in o]))
                rec[f"{lib}_import_seconds"] = float(np.median([r["import_seconds"] for r in o]))
                rec[f"{lib}_matched"] = o[-1]["n_matched"]
                if lib == "r":
                    rec["r_source"] = "this run"
            if rec.get("py_first_seconds") and rec.get("r_first_seconds"):
                rec["speedup_first"] = rec["r_first_seconds"] / rec["py_first_seconds"]
            if rec.get("py_steady_seconds") and rec.get("r_steady_seconds"):
                rec["speedup_steady"] = rec["r_steady_seconds"] / rec["py_steady_seconds"]
            rec["agreement"] = compare(key, results.get("py"), results.get("r"), treat)
            rows.append(rec)
            print(f"n={n:>8} {key:18s} py first/steady={rec.get('py_first_seconds', np.nan):8.3f}/"
                  f"{rec.get('py_steady_seconds', np.nan):8.3f}s R first/steady="
                  f"{rec.get('r_first_seconds', np.nan):8.3f}/{rec.get('r_steady_seconds', np.nan):8.3f}s "
                  f"{str(rec.get('r_status', ''))[:30]:30s} {rec['agreement']}", flush=True)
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
             f"Date: {env.get('date')}. Threads requested: {env.get('threads_requested')}.",
             f"Protocol: {env.get('protocol')}.", "",
             "Seconds per call (median). 'first' = first call in a fresh process; 'steady' = later "
             "calls in the same process. cpu/wall = CPU time over wall time of the first call. "
             "Speedups use first calls (R above 100,000 units has first calls only).", "",
             "| n | method | py first | py steady | py cpu/wall | R first | R steady | R source | "
             "speedup (first) | agreement |", "|---|---|---|---|---|---|---|---|---|---|"]
    for _, r in df.iterrows():
        def g(c):
            v = r.get(c)
            return "" if v is None or (isinstance(v, float) and np.isnan(v)) else v
        rs = fmt_s(g("r_first_seconds") or None) if r.get("r_status") == "ok" else str(r.get("r_status", ""))
        ps = fmt_s(g("py_first_seconds") or None) if r.get("py_status") == "ok" else str(r.get("py_status", ""))
        sp = g("speedup_first")
        sp = f"{sp:.1f}x" if sp != "" else ""
        cr = g("py_cpu_ratio")
        lines.append(f"| {int(r['n']):,} | {r['method']} | {ps} | {fmt_s(g('py_steady_seconds') or None)} | "
                     f"{'' if cr == '' else f'{cr:.2f}'} | {rs} | {fmt_s(g('r_steady_seconds') or None)} | "
                     f"{g('r_source')} | {sp} | {g('agreement')} |")
    (RES / "results.md").write_text("\n".join(lines) + "\n")
    print("\nWrote", RES / "results.md")


if __name__ == "__main__":
    main()
