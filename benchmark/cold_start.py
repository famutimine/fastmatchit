"""Start-up cost of fastmatchit: import time and the first matchit() call in a new process.

Numba compiles the matching kernels the first time they run and stores them in a cache on
disk, so the first call after installation is slower than later ones. For each method this
script starts a fresh Python process twice:

  * "empty cache": the Numba cache of fastmatchit is deleted first (first use after install);
  * "cached": the cache written by the previous run is used (every later session).

In each process it times `import fastmatchit` and the first `matchit()` call on 1,000 units.

Usage: python benchmark/cold_start.py [--threads N]
Writes benchmark/results_cold/cold_start.csv and cold_start.md.
"""
import argparse
import json
import pathlib
import subprocess
import sys
import time

import pandas as pd

HERE = pathlib.Path(__file__).parent.resolve()
OUT = HERE / "results_cold"
SPEC = json.loads((HERE / "methods.json").read_text())

CHILD = r"""
import json, sys, time, warnings
warnings.simplefilter("ignore")
t0 = time.perf_counter()
import fastmatchit as fm
t_import = time.perf_counter() - t0
sys.path.insert(0, sys.argv[1])
from make_data import simulate
spec = json.loads(open(sys.argv[2]).read())
kw = dict(spec["methods"][sys.argv[3]]["py"])
do_summary = kw.pop("_summary", False)
d = simulate(1000, seed=1)
d["cat"] = d["cat"].astype("category")
t0 = time.perf_counter()
m = fm.matchit(spec["formula"], data=d, **kw)
if do_summary:
    m.summary()
t_first = time.perf_counter() - t0
t0 = time.perf_counter()
m = fm.matchit(spec["formula"], data=d, **kw)
if do_summary:
    m.summary()
t_second = time.perf_counter() - t0
print(json.dumps(dict(import_seconds=t_import, first_call_seconds=t_first,
                      second_call_seconds=t_second, version=fm.__version__)))
"""


def numba_cache_files():
    import fastmatchit
    pkg = pathlib.Path(fastmatchit.__file__).parent
    return [f for f in pkg.rglob("*") if f.suffix in (".nbi", ".nbc")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=0)
    a = ap.parse_args()
    sys.path.insert(0, str(HERE))
    import run_benchmark as rb
    env = rb.thread_env(a.threads)
    OUT.mkdir(exist_ok=True)
    rows = []
    for key in SPEC["methods"]:
        for mode in ("empty cache", "cached"):
            if mode == "empty cache":
                for f in numba_cache_files():
                    f.unlink()
            r = subprocess.run([sys.executable, "-c", CHILD, str(HERE), str(HERE / "methods.json"), key],
                               capture_output=True, text=True, env=env)
            if r.returncode != 0:
                print(key, mode, "failed:", r.stderr.strip().splitlines()[-1:])
                continue
            res = json.loads(r.stdout.strip().splitlines()[-1])
            rows.append(dict(method=key, mode=mode, **res))
            print(f"{key:16s} {mode:12s} import {res['import_seconds']:6.2f} s  "
                  f"first call {res['first_call_seconds']:6.2f} s  "
                  f"second call {res['second_call_seconds']:6.3f} s", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "cold_start.csv", index=False, lineterminator="\n")
    lines = ["# fastmatchit start-up cost (1,000 units)", "",
             f"Date: {time.strftime('%Y-%m-%d %H:%M')}; fastmatchit {df['version'].iloc[0]}; "
             f"threads: {a.threads or 'default (all)'}", "",
             "| method | Numba cache | import (s) | first call (s) | second call (s) |",
             "|---|---|---|---|---|"]
    for _, r in df.iterrows():
        lines.append(f"| {r['method']} | {r['mode']} | {r['import_seconds']:.2f} | "
                     f"{r['first_call_seconds']:.2f} | {r['second_call_seconds']:.3f} |")
    (OUT / "cold_start.md").write_text("\n".join(lines) + "\n")
    print("Wrote", OUT / "cold_start.md")


if __name__ == "__main__":
    main()
