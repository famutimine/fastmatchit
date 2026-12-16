"""Replication script for "fastmatchit: Fast, Scalable Matching for Causal Inference in Python".

Reproduces the tables and figures of the paper in about an hour on a 6-core desktop:

  Part 1  Example on the Lalonde data: matching, balance table, Love plot, density plot,
          treatment effect (Section "Illustration").
  Part 2  Agreement with R MatchIt over 230 configurations on 5 datasets, using the stored
          R reference results (Section "Validation"). With --run-r, the reference results are
          first rebuilt with the R installed on this machine.
  Part 3  Speed against R MatchIt on simulated data with 1,000 to 100,000 units, one run per
          cell, 15-minute limit per run (Section "Speed"). Needs R with MatchIt and optmatch;
          without R only fastmatchit is timed.
  Part 4  fastmatchit on 1,000,000 units (all methods) and the scale figure.

Usage (from the repository root, after `pip install -e .`):
    python replication/replication.py              # parts 1, 2 and 4, and part 3 if R is found
    python replication/replication.py --run-r      # also rebuild the R references (part 2)
    python replication/replication.py --quick      # smaller sizes, for a check in minutes

Outputs are written to replication/output/. The full benchmark reported in the paper (up to
22 million units, three repeats, R runs without time limit) is in benchmark/ (see
benchmark/REPRODUCE.md); it takes several hours, mostly waiting for R.
"""
import argparse
import json
import pathlib
import platform
import shutil
import subprocess
import sys
import time
import warnings

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "replication" / "output"
SEED = 2026


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def find_rscript():
    p = shutil.which("Rscript")
    if p:
        return p
    for c in sorted(pathlib.Path("C:/Program Files/R").glob("R-*/bin/Rscript.exe")):
        p = str(c)
    return p


# --------------------------------------------------------------------------- part 1

def part1():
    import matplotlib
    matplotlib.use("Agg")
    import fastmatchit as fm
    log("Part 1: Lalonde example")
    d = fm.load_lalonde()
    f = "treat ~ age + educ + race + married + nodegree + re74 + re75"
    m = fm.matchit(f, data=d, method="full", estimand="ATT")
    s = m.summary()
    s.sum_all.round(3).to_csv(OUT / "table1_balance_before.csv")
    s.sum_matched.round(3).to_csv(OUT / "table1_balance_after.csv")
    s.nn.to_csv(OUT / "table1_sample_sizes.csv")
    s.plot(var_order="unmatched").savefig(OUT / "figure1_love_plot.pdf", bbox_inches="tight")
    figs = m.plot(type="density", which_xs=["age", "re74", "race"])
    (figs[0] if isinstance(figs, list) else figs).savefig(OUT / "figure2_density.pdf",
                                                          bbox_inches="tight")
    e = m.estimate_effect("re78")
    e.to_frame().to_csv(OUT / "table2_effect.csv", index=False)
    print(s)
    print(e)


# --------------------------------------------------------------------------- part 2

def part2(run_r):
    log("Part 2: agreement with R MatchIt (230 configurations)")
    if run_r:
        rs = find_rscript()
        if not rs:
            log("  Rscript not found; using the stored reference results")
        else:
            subprocess.run([sys.executable, str(ROOT / "tests" / "validation" / "make_reference.py"), rs],
                           check=True)
    r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                        str(ROOT / "tests" / "test_validation.py"), "-rA"],
                       capture_output=True, text=True)
    (OUT / "table3_validation_log.txt").write_text(r.stdout[-200000:])
    sys.path.insert(0, str(ROOT / "tests" / "validation"))
    sys.path.insert(0, str(ROOT / "tests"))
    import test_validation as tv
    rows = []
    for ds, cfg in tv.CASES:
        status = "passed" if f"[{ds}-{cfg['name']}]" in r.stdout and \
            f"FAILED tests/test_validation.py::test_against_r[{ds}-{cfg['name']}]" not in r.stdout else "failed"
        kind = ("equivalent (tie-breaking)" if (ds, cfg["name"]) in tv.TIE_SENSITIVE else
                "alternative optimum" if (ds, cfg["name"]) in tv.ALT_OPTIMUM else
                "total distance <= R" if cfg["check"] == "cost" else "identical")
        rows.append(dict(dataset=ds, configuration=cfg["name"], method=cfg["method"],
                         criterion=kind, result=status))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "table3_validation.csv", index=False)
    summ = t.groupby(["criterion", "result"]).size().unstack(fill_value=0)
    summ.to_csv(OUT / "table3_validation_summary.csv")
    print(summ)


# --------------------------------------------------------------------------- part 3

def part3(sizes, timeout):
    log(f"Part 3: speed against R MatchIt, sizes {sizes}")
    bench = ROOT / "benchmark"
    rs = find_rscript()
    cmd = [sys.executable, str(bench / "run_benchmark.py"), "--sizes", *map(str, sizes),
           "--repeats", "1", "--timeout", str(timeout)]
    cmd += ["--rscript", rs] if rs else ["--skip-r"]
    subprocess.run(cmd, check=True)
    for f in ("results.md", "results.csv", "speed.png", "speed.pdf", "environment.json"):
        if (bench / "results" / f).exists():
            shutil.copy(bench / "results" / f, OUT / f"table4_{f}")


# --------------------------------------------------------------------------- part 4

def part4(n):
    log(f"Part 4: fastmatchit on {n:,} units")
    import fastmatchit as fm
    sys.path.insert(0, str(ROOT / "benchmark"))
    from make_data import simulate
    spec = json.loads((ROOT / "benchmark" / "methods.json").read_text())
    warm = simulate(3000, seed=1)
    warm["cat"] = warm["cat"].astype("category")
    d = simulate(n, seed=SEED)
    d["cat"] = d["cat"].astype("category")
    rows = []
    for key, s in spec["methods"].items():
        kw = {k: v for k, v in s["py"].items() if not k.startswith("_")}
        fm.matchit(spec["formula"], data=warm, **kw).summary()          # compile, not timed
        t0 = time.perf_counter()
        m = fm.matchit(spec["formula"], data=d, **kw)
        el = time.perf_counter() - t0
        if s["py"].get("_summary"):
            t0 = time.perf_counter()
            m.summary()
            el = time.perf_counter() - t0
        rows.append(dict(method=key, seconds=round(el, 3), matched=int((m.weights > 0).sum())))
        log(f"  {key:16s} {el:8.2f} s")
    pd.DataFrame(rows).to_csv(OUT / "table5_one_million.csv", index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-r", action="store_true", help="rebuild R references in part 2")
    ap.add_argument("--quick", action="store_true", help="small sizes, minutes instead of an hour")
    ap.add_argument("--parts", nargs="+", type=int, default=[1, 2, 3, 4])
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    warnings.simplefilter("ignore")
    import fastmatchit
    info = dict(python=sys.version.split()[0], platform=platform.platform(),
                fastmatchit=fastmatchit.__version__, numpy=np.__version__, pandas=pd.__version__,
                started=time.strftime("%Y-%m-%d %H:%M"))
    t0 = time.time()
    if 1 in a.parts:
        part1()
    if 2 in a.parts:
        part2(a.run_r)
    if 3 in a.parts:
        part3([1000, 10000] if a.quick else [1000, 10000, 100000], 120 if a.quick else 900)
    if 4 in a.parts:
        part4(100_000 if a.quick else 1_000_000)
    info["minutes"] = round((time.time() - t0) / 60, 1)
    (OUT / "session_info.json").write_text(json.dumps(info, indent=1))
    log(f"Done in {info['minutes']} minutes. Outputs in {OUT}")


if __name__ == "__main__":
    main()
