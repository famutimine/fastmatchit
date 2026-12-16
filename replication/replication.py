"""Replication script for "fastmatchit: Fast and Scalable Matching for Causal
Inference in Python".

Reproduces the tables and figures of the paper in about an hour on a 6-core desktop:

  Part 1  Section 4 (Illustration): the code of the paper on the Lalonde data, with its
          printed output and Figures 1 and 2.
  Part 2  Agreement with R MatchIt over 230 configurations on 5 datasets, using the stored
          R reference results (Section 5, Table 2). With --run-r, the reference results are
          first rebuilt with the R installed on this machine.
  Part 3  Speed against R MatchIt on simulated data with 1,000 to 100,000 units, one run per
          cell, 15-minute limit per run (Section 6, Table 3 and Figure 3). Needs R with
          MatchIt and optmatch; without R only fastmatchit is timed.
  Part 4  fastmatchit on 1,000,000 units, all methods (Table 3, fastmatchit column).

Usage (from the repository root, after `pip install -e .`):
    python replication/replication.py              # parts 1, 2 and 4, and part 3 if R is found
    python replication/replication.py --run-r      # also rebuild the R references (part 2)
    python replication/replication.py --quick      # smaller sizes, for a check in minutes

Outputs are written to replication/output/. The full benchmark reported in the paper (up to
22 million units, three repeats, R runs without time limit) is in benchmark/ (see
benchmark/REPRODUCE.md), together with the 22-million-unit test (Table 4) and the
comparison with other Python packages (Table 5); it takes several hours, mostly waiting for R.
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
    """Section 4: the code of the illustration, run as printed in the paper."""
    import contextlib
    import io
    import matplotlib
    matplotlib.use("Agg")
    import fastmatchit as fm
    log("Part 1: Lalonde example (Section 4, Figures 1 and 2)")
    pd.set_option("display.width", 78)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        lalonde = fm.load_lalonde()
        print(lalonde.head(3))
        f = "treat ~ age + educ + race + married + nodegree + re74 + re75"
        m0 = fm.matchit(f, data=lalonde, method=None)
        s0 = m0.summary()
        cols = ["Means Treated", "Means Control", "Std. Mean Diff."]
        print(s0.sum_all[cols].round(3))
        m1 = fm.matchit(f, data=lalonde, method="nearest", distance="glm")
        print(m1)
        s1 = m1.summary(un=False)
        print(s1.sum_matched[cols].round(3))
        m2 = fm.matchit(f, data=lalonde, method="full", estimand="ATT")
        s2 = m2.summary()
        print(s2.sum_matched[cols].round(3))
        print(s2.nn)
        s2.plot().savefig(OUT / "figure1_love_plot.pdf", bbox_inches="tight")
        m2.plot(type="density", which_xs=["age", "married", "re75"],
                figsize=(6, 6)).savefig(
            OUT / "figure2_density.pdf", bbox_inches="tight")
        print(m2.estimate_effect("re78"))
        md = m2.match_data()
        print(md[["treat", "re78", "distance", "weights", "subclass"]].head(4))
        m3 = fm.matchit(f, data=lalonde, method="nearest",
                        distance="mahalanobis", exact=["married"],
                        caliper={"age": 0.25}, std_caliper=True)
        print(m3)
        print(m3.summary(un=False).nn)
    (OUT / "section4_output.txt").write_text(buf.getvalue())
    print(buf.getvalue())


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
    (OUT / "table2_validation_log.txt").write_text(r.stdout[-200000:])
    sys.path.insert(0, str(ROOT / "tests" / "validation"))
    sys.path.insert(0, str(ROOT / "tests"))
    import test_validation as tv
    import fastmatchit as fm
    rows = []
    for ds, cfg in tv.CASES:
        ref = tv.REF[ds][cfg["name"]]
        status = ("failed" if f"FAILED tests/test_validation.py::test_against_r[{ds}-{cfg['name']}]"
                  in r.stdout else "passed")
        if "error" in ref:
            rows.append(dict(dataset=ds, configuration=cfg["name"], method=cfg["method"],
                             outcome="both error", units_differing=None, distance_ratio=None,
                             result=status))
            continue
        d = tv.data(ds)
        formula = cfg["formula"] or tv.DATASETS[ds]["formula"]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m = fm.matchit(formula, data=d, method=cfg["method"], **cfg["py"])
        rw = np.array([np.nan if v is None else v for v in ref["weights"]], float)
        diff = int((np.abs(m.weights.to_numpy() - rw) > 1e-8).sum())
        ratio = None
        if diff == 0:
            outcome = "identical weights"
        elif cfg["check"] == "cost":
            t = m.treat.to_numpy()
            x = np.asarray(ref["distance"], float) if "distance" in ref else m.distance.to_numpy()
            rsub = np.array([-1 if v is None else v - 1 for v in ref["subclass"]], int)
            a_, b_ = tv._cost(np.asarray(m.subclass.cat.codes), x, t), tv._cost(rsub, x, t)
            ratio = a_ / b_ if b_ > 0 else 1.0
            outcome = "same distance" if abs(a_ - b_) <= 1e-9 * max(1.0, b_) else \
                ("lower distance" if a_ < b_ else "higher distance")
        else:
            outcome = "tied distances"
        rows.append(dict(dataset=ds, configuration=cfg["name"], method=cfg["method"],
                         outcome=outcome, units_differing=diff, distance_ratio=ratio,
                         result=status))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "table2_validation.csv", index=False)
    summ = pd.crosstab(t["method"], t["outcome"], margins=True, margins_name="Total")
    summ.to_csv(OUT / "table2_validation_summary.csv")
    print(summ)
    print(t["result"].value_counts())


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
            shutil.copy(bench / "results" / f, OUT / f"table3_figure3_{f}")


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
    pd.DataFrame(rows).to_csv(OUT / "table3_fastmatchit_one_million.csv", index=False)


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
