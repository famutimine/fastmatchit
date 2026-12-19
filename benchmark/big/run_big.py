"""fastmatchit-only scale test: 2,000,000 treated and 20,000,000 control units, 20 covariates.

Usage:
    python run_big.py                       # full size, all methods, 1 hour limit per method
    python run_big.py --treated 200000 --controls 2000000 --timeout 1200

Each method runs once in its own process (the data are regenerated from the fixed seed in
each process). Timing covers matchit() only; summary() and estimate_effect() are timed
separately. Results go to results_big/ (results_big.csv, results_big.md, raw/*.json,
environment.json).
"""
import argparse
import csv
import json
import os
import pathlib
import platform
import subprocess
import sys
import time

HERE = pathlib.Path(__file__).parent
ALL = ["nearest", "nearest_caliper", "nearest_ratio2", "nearest_replace", "nearest_exact",
       "nearest_mahvars3", "optimal", "full", "quick", "subclass", "exact", "cem",
       "summary", "estimate_effect"]
# Mahalanobis nearest neighbor matching on 20 covariates is not in the default list: KD-trees
# lose their advantage in 20 dimensions, so 2M x 20M takes hours; add it with --methods.


def environment(args):
    env = dict(python=sys.version.split()[0], platform=platform.platform(),
               machine=platform.machine(), command=" ".join(sys.argv),
               n_treated=args.treated, n_control=args.controls, timeout_seconds=args.timeout)
    try:
        import psutil
        env["logical_cpus"] = psutil.cpu_count()
        env["physical_cpus"] = psutil.cpu_count(logical=False)
        env["ram_gb"] = round(psutil.virtual_memory().total / 2**30, 1)
    except Exception:
        env["logical_cpus"] = os.cpu_count()
    if platform.system() == "Windows":
        try:
            out = subprocess.run(["powershell", "-NoProfile", "-Command",
                                  "(Get-CimInstance Win32_Processor).Name"],
                                 capture_output=True, text=True, timeout=30).stdout.strip()
            env["cpu"] = out
        except Exception:
            pass
    else:
        try:
            for line in open("/proc/cpuinfo"):
                if line.startswith("model name"):
                    env["cpu"] = line.split(":", 1)[1].strip()
                    break
        except Exception:
            pass
    for mod in ("fastmatchit", "numpy", "scipy", "pandas", "numba", "sklearn"):
        try:
            env[mod] = __import__(mod).__version__
        except Exception:
            pass
    return env


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--treated", type=int, default=2_000_000)
    ap.add_argument("--controls", type=int, default=20_000_000)
    ap.add_argument("--timeout", type=int, default=3600)
    ap.add_argument("--methods", nargs="*", default=ALL)
    ap.add_argument("--out", default=str(HERE / "results_big"))
    args = ap.parse_args()
    out = pathlib.Path(args.out)
    (out / "raw").mkdir(parents=True, exist_ok=True)
    (out / "environment.json").write_text(json.dumps(environment(args), indent=1))

    rows = []
    for key in args.methods:
        f = out / "raw" / f"{key}.json"
        t0 = time.time()
        status = "ok"
        try:
            p = subprocess.run([sys.executable, str(HERE / "bench_big_one.py"), key,
                                str(args.treated), str(args.controls), str(f)],
                               capture_output=True, text=True, timeout=args.timeout)
            if p.returncode != 0:
                err = (p.stderr or "").strip().splitlines()
                status = "error: " + (err[-1] if err else f"exit {p.returncode}")
                if "MemoryError" in (p.stderr or "") or "Unable to allocate" in (p.stderr or ""):
                    status = "out of memory"
        except subprocess.TimeoutExpired:
            status = f"time limit ({args.timeout} s)"
        wall = time.time() - t0
        r = json.loads(f.read_text()) if status == "ok" and f.exists() else {}
        row = dict(method=key, status=status,
                   match_seconds=r.get("match_seconds"),
                   extra_seconds=r.get("extra_seconds"),
                   n_matched=r.get("n_matched"), n_matched_treated=r.get("n_matched_treated"),
                   peak_memory_gb=None if r.get("peak_memory_mb") is None
                   else round(r["peak_memory_mb"] / 1024, 2),
                   process_wall_seconds=round(wall, 1), data_sha256=r.get("data_sha256"),
                   match_incremental_gb=None if r.get("match_incremental_mb") is None
                   else round(r["match_incremental_mb"] / 1024, 2),
                   extra_incremental_gb=None if r.get("extra_incremental_mb") is None
                   else round(r["extra_incremental_mb"] / 1024, 2),
                   solver_status=r.get("solver_status"),
                   effect=r.get("effect"), effect_se=r.get("effect_se"),
                   effect_vcov=r.get("effect_vcov"), effect_df=r.get("effect_df"))
        rows.append(row)
        ms = "" if row["match_seconds"] is None else f"{row['match_seconds']:.1f}s"
        es = "" if row["extra_seconds"] is None else f" (+{row['extra_seconds']:.1f}s)"
        print(f"{key:<16} {status:<28} match {ms:>9}{es}  peak {row['peak_memory_gb']} GB", flush=True)
        with open(out / "results_big.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)

    lines = [f"# fastmatchit at scale: {args.treated:,} treated, {args.controls:,} control, "
             "20 covariates", "",
             "| Method | Status | matchit() seconds | Extra step seconds | Matched units | Peak memory (GB) |",
             "|---|---|---|---|---|---|"]
    for r in rows:
        f2 = lambda v, d=1: "" if v is None else f"{v:,.{d}f}"
        nm = "" if r["n_matched"] is None else f"{r['n_matched']:,}"
        lines.append(f"| {r['method']} | {r['status']} | {f2(r['match_seconds'])} | "
                     f"{f2(r['extra_seconds'])} | {nm} | {f2(r['peak_memory_gb'], 2)} |")
    lines += ["", "Extra step: summary() for `summary`, estimate_effect() for `estimate_effect`.",
              "Each method was run once in a fresh process; Numba compilation is excluded."]
    (out / "results_big.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
