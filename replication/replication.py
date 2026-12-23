"""Replication script for "fastmatchit: Fast and Scalable Matching for Causal
Inference in Python".

  Part 1  Section 4 (Illustration): the code of the paper on the LaLonde data, with its
          printed output and Figures 1 and 2.
  Part 2  Agreement with R MatchIt: the case ledger over 250 configurations on 5 datasets,
          from the stored R reference results (Section 5, Table 3), and the test suite that
          enforces it. With --run-r the R references are rebuilt first.
  Part 3  Solver, tie, thread, GLM and effect-estimation tests (Sections 3 and 5) and the
          coverage study of Table 5 (2,000 outcome vectors per design with --quick).
  Part 4  Optional fresh measurements through 100,000 units, with R if present.
          The article reports only fastmatchit scaling for this grid.
  Part 5  fastmatchit alone at the largest size of Table 6 (1,000,000 units).

Usage (from the repository root):
    pip install . -r replication/requirements-replication.txt
    python replication/replication.py                 # all parts (about 1.5 hours with R)
    python replication/replication.py --quick         # smaller sizes, about 30 minutes with R
    python replication/replication.py --tables-only   # tables, quoted numbers and Figure 3
                                                      # from the stored results
    python replication/replication.py --parts 1 2     # selected parts

Outputs go to replication/output/. The script stops with a nonzero exit code when any part
fails, and lists the failures. The full benchmark (all sizes, the 22-million-unit test, the
data regimes and the comparison with other Python packages) is in benchmark/REPRODUCE.md.
"""
import argparse
import json
import pathlib
import platform
import shutil
import subprocess
import sys
import time

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "replication" / "output"
STORED = ROOT / "benchmark" / "results_paper"
SEED = 2026
FAILURES = []


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def fail(part, msg):
    FAILURES.append(f"{part}: {msg}")
    log(f"FAILED {part}: {msg}")


def run(part, cmd, logfile):
    """Run a command, keep its output and error stream, record a failure on nonzero exit."""
    log("  " + " ".join(str(c) for c in cmd))
    r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True)
    (OUT / logfile).write_text(r.stdout + "\n--- stderr ---\n" + r.stderr)
    if r.returncode != 0:
        fail(part, f"exit code {r.returncode}; see {logfile}")
    return r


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
    log("Part 1: LaLonde example (Section 4, Figures 1 and 2)")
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
        print(m2.solver_info[0]["status"])
        s2.plot().savefig(OUT / "figure1_love_plot.pdf", bbox_inches="tight")
        m2.plot(type="density", which_xs=["age", "married", "re75"],
                figsize=(6, 6)).savefig(OUT / "figure2_density.pdf", bbox_inches="tight")
        print(m2.estimate_effect("re78"))
        md = m2.match_data()
        print(md[["treat", "re78", "distance", "weights", "subclass"]].head(4))
        m3 = fm.matchit(f, data=lalonde, method="nearest",
                        distance="mahalanobis", exact=["married"],
                        caliper={"age": 0.25}, std_caliper=True)
        print(m3)
        print(m3.summary(un=False).nn.loc[["Matched", "Unmatched"]])
        try:
            fm.matchit(f, data=lalonde, method="full", max_contorls=3)
        except TypeError as e:
            print(f"TypeError: {e}")
        # Section 4.4: design checks mentioned in the text
        m4 = fm.matchit(f, data=lalonde, method="full", estimand="ATT", caliper=0.1)
        e4 = m4.estimate_effect("re78")
        print("full matching, caliper 0.1:", round(e4.estimate), round(e4.std_error),
              int(((m4.weights > 0) & (m4.treat == 1)).sum()), "treated retained")
        md2 = m2.match_data()
        wc = md2.weights[md2.treat == 0]
        print("largest control weight:", round(float(wc.max()), 1),
              "share of ten largest:", round(float(wc.nlargest(10).sum() / wc.sum()), 3))
        # sensitivity analyses: the HC1 option, nearest neighbor, and
        # equal-score exchange with the same total distance
        print("HC1 standard error:", m2.estimate_effect("re78", vcov="cluster"))
        e1 = m1.estimate_effect("re78")
        print("1:1 nearest:", round(e1.estimate), round(e1.std_error))
        from fastmatchit._weights import weights_from_subclass, make_sum_to_n
        # For a sensitivity analysis, exchange the first pair with equal scores
        # and the same treatment, but different full-matching weights.
        t = lalonde["treat"].to_numpy()
        x = m2.distance.to_numpy()
        codes = pd.factorize(m2.subclass,sort=False)[0]
        i,j = next((i,j) for i in range(len(x)) for j in range(i+1,len(x))
                   if t[i]==t[j] and x[i]==x[j] and m2.weights.iloc[i]!=m2.weights.iloc[j])
        codes[i],codes[j]=codes[j],codes[i]
        w_alt=make_sum_to_n(weights_from_subclass(codes,t,"ATT"),t)
        md_alt=lalonde.assign(weights=w_alt,subclass=codes)
        cost_alt=0.0
        for sc in np.unique(codes[codes>=0]):
            mem=np.nonzero(codes==sc)[0]
            cost_alt+=np.abs(x[mem][t[mem]==1][:,None]-x[mem][t[mem]==0][None,:]).sum()
        e_alt=m2.estimate_effect("re78",data=md_alt)
        assert np.isclose(cost_alt,m2.solver_info[0]["objective"],rtol=0,atol=1e-10)
        print("Equal-score exchange at one-based rows", i+1,j+1, "objective", round(cost_alt,8),
              "ATT",round(e_alt.estimate),"SE",round(e_alt.std_error))
    (OUT / "section4_output.txt").write_text(buf.getvalue())
    import re
    article = (ROOT / "replication" / "example_output.txt").read_text(encoding="utf8")
    blocks = re.findall(r"\\begin{CodeOutput}(.*?)\\end{CodeOutput}", article, re.S)
    if len(blocks) != 7:
        fail("illustration", "Expected seven printed output blocks")
    output = " ".join(buf.getvalue().split())
    for index, block in enumerate(blocks, start=1):
        if " ".join(block.split()) not in output:
            fail("illustration", f"Printed output block {index} differs from the article")
    print(buf.getvalue())


# --------------------------------------------------------------------------- record checks

R_PACKAGES = {"MatchIt": "4.8.2", "optmatch": "0.10.8", "quickmatch": "0.2.3",
              "scclust": "0.2.5", "Matching": "4.10-15", "rgenoud": "5.9-0.11",
              "highs": "1.15.1-2", "sandwich": "3.1-3", "marginaleffects": "1.0.0",
              "clubSandwich": "0.7.1", "jsonlite": None}


def r_preflight(rs, part):
    """Check that every R namespace used by the benchmark and the reference scripts loads,
    and record its version; a missing package is a failure, a different version a note."""
    r = run(part, [rs, ROOT / "benchmark" / "check_r_packages.R"], f"{part.replace(' ', '')}_r_packages.txt")
    if r.returncode != 0:
        fail(part, "R packages missing; run Rscript benchmark/install_r_packages.R")
        return False
    return True


def check_speed(df, sizes, methods, has_r):
    """Every (size, method) cell exactly once; every successful measurement finite and
    positive; every other status a failure except the documented R memory limit."""
    out = []
    key = list(zip(df["n"].astype(int), df["method"]))
    dup = sorted({k for k in key if key.count(k) > 1})
    if dup:
        out.append(f"duplicate cells in results.csv: {dup[:10]}")
    expected = {(int(n), k) for n in sizes for k in methods}
    if expected - set(key):
        out.append(f"cells missing from results.csv: {sorted(expected - set(key))[:10]}")
    if set(key) - expected:
        out.append(f"unexpected cells in results.csv: {sorted(set(key) - expected)[:10]}")
    for _, r in df.iterrows():
        for side, pre in (("Python", "py"), ("R", "r")):
            if side == "R" and not has_r:
                continue
            st = str(r.get(f"{pre}_status", ""))
            if st == "ok":
                # a missing, infinite, negative or (Python) zero time is a failure. R's process
                # clock has a resolution of 0.01 s, so a very short R call can record 0: such a
                # time is censored, reported here and excluded from speed ratios
                vals = [r.get(f"{pre}_first_seconds"), r.get(f"{pre}_steady_seconds")]
                fin = all(pd.notna(v) and np.isfinite(float(v)) for v in vals)
                if not fin or any(float(v) < 0 for v in vals) or \
                        (side == "Python" and any(float(v) == 0 for v in vals)):
                    out.append(f"{side} n={int(r['n'])} {r['method']}: status ok but "
                               f"invalid time {vals}")
                elif any(float(v) == 0 for v in vals):
                    log(f"  censored: R n={int(r['n'])} {r['method']}: time 0 (below the "
                        "clock resolution; excluded from ratios)")
                continue
            # documented outcome: MatchIt's optimal and full matching allocate a dense distance
            # matrix and run out of memory at 100,000 units on a 16 GB computer (Section 6)
            if side == "R" and st.startswith("out of memory") and int(r["n"]) >= 100_000 \
                    and str(r["method"]).startswith(("optimal", "full")):
                log(f"  expected: R n={int(r['n'])} {r['method']}: {st}")
                continue
            out.append(f"{side} n={int(r['n'])} {r['method']}: {st}")
    return out


STOCHASTIC_DATASETS = ("lalonde", "lalonde_dw", "nuclearplants")
STOCHASTIC_SEEDS = tuple(float(i) for i in range(1, 31))
STOCHASTIC_TOLS = (0.1, 0.05, 0.01)
STOCHASTIC_KEYS = {(d, "genetic", s) for d in STOCHASTIC_DATASETS for s in STOCHASTIC_SEEDS} | \
    {(d, "cardinality", t) for d in STOCHASTIC_DATASETS for t in STOCHASTIC_TOLS}
STOCHASTIC_CASES = len(STOCHASTIC_KEYS)          # 3 datasets x (30 seeds + 3 tolerances) = 99
STOCHASTIC_METRICS = ["seconds", "matched_treated", "matched_control", "ess_control",
                      "max_abs_smd", "mean_abs_smd", "max_ecdf"]
# the one case with no nonempty design, and the failure each program must report for it.
# Python reports the infeasibility proven by HiGHS; MatchIt stops with an internal R error,
# which is recorded as the documented outcome but is not itself evidence of infeasibility.
STOCHASTIC_EXPECTED_ERRORS = {
    ("nuclearplants", "cardinality", 0.01): {
        "python": r"no units were matched; the balance constraints cannot be met",
        "r": r"missing value where TRUE/FALSE needed"}}
# solver status recorded for each method and program
STOCHASTIC_STATUS = {("genetic", "python"): {""}, ("genetic", "r"): {""},
                     ("cardinality", "python"): {"optimal"},
                     ("cardinality", "r"): {"not reported by MatchIt"}}


def check_stochastic(df, side):
    """The exact set of 99 documented cases once each, every reported metric finite, the
    permitted solver status for each method, a positive time (R: a time of zero is censored
    at the 0.01 s clock resolution and reported, not failed) and, for the designated empty
    cardinality design, the documented failure of each program."""
    import re
    out = []
    side = side.lower()
    keys = [(str(d), str(m), round(float(s), 6)) for d, m, s in
            zip(df["dataset"], df["method"], df["setting"])]
    dup = sorted({k for k in keys if keys.count(k) > 1})
    if dup:
        out.append(f"{side}: repeated cases {dup[:5]}")
    if set(keys) - STOCHASTIC_KEYS:
        out.append(f"{side}: unexpected cases {sorted(set(keys) - STOCHASTIC_KEYS)[:5]}")
    if STOCHASTIC_KEYS - set(keys):
        out.append(f"{side}: missing cases {sorted(STOCHASTIC_KEYS - set(keys))[:5]}")
    if len(df) != STOCHASTIC_CASES:
        out.append(f"{side}: {len(df)} rows (expected {STOCHASTIC_CASES})")
    for col in STOCHASTIC_METRICS:
        if col not in df.columns:
            out.append(f"{side}: column {col} missing")
    for k, (_, r) in zip(keys, df.iterrows()):
        st = str(r.get("status", "")) if pd.notna(r.get("status")) else ""
        if k in STOCHASTIC_EXPECTED_ERRORS:
            pat = STOCHASTIC_EXPECTED_ERRORS[k][side]
            if not (st.startswith("error") and re.search(pat, st)):
                out.append(f"{side} {k}: expected the documented error ({pat}), got "
                           f"{st or 'a result'}")
            continue
        if st.startswith("error"):
            out.append(f"{side} {k}: {st}")
            continue
        allowed = STOCHASTIC_STATUS.get((k[1], side), {""})
        if st not in allowed:
            out.append(f"{side} {k}: status '{st}' not among {sorted(allowed)}")
        vals = {c: r.get(c) for c in STOCHASTIC_METRICS}
        bad = [c for c, v in vals.items()
               if v is None or pd.isna(v) or not np.isfinite(float(v))]
        if bad:
            out.append(f"{side} {k}: missing or nonfinite {bad}")
            continue
        t = float(vals["seconds"])
        if t < 0 or (t == 0 and side == "python"):
            out.append(f"{side} {k}: invalid time {t}")
        elif t == 0:
            log(f"  censored: {side} {k} time 0 (below the clock resolution)")
    return out


# --------------------------------------------------------------------------- part 2

def part2(run_r):
    log("Part 2: agreement with R MatchIt (Section 5, Table 3)")
    if run_r:
        rs = find_rscript()
        if not rs:
            fail("part 2", "--run-r given but Rscript not found")
            return
        if not r_preflight(rs, "part 2"):
            return
        run("part 2", [sys.executable, ROOT / "tests" / "validation" / "make_reference.py", rs],
            "part2_make_reference_log.txt")
    r = run("part 2", [sys.executable, ROOT / "tests" / "validation" / "ledger.py", OUT / "table3"],
            "part2_ledger_log.txt")
    if r.returncode == 0:
        led = pd.read_csv(OUT / "table3" / "validation_ledger.csv")
        print(pd.read_csv(OUT / "table3" / "validation_summary.csv").to_string(index=False))
        bad = led[led.category.isin(["higher total distance", "error mismatch"])]
        if len(bad):
            fail("part 2", f"{len(bad)} cases worse than R or with mismatched errors")
    run("part 2", [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                   ROOT / "tests" / "test_validation.py"], "part2_pytest_log.txt")
    log("Part 2b: genetic and cardinality matching over seeds and tolerances (Table 4)")
    cmd = [sys.executable, ROOT / "tests" / "validation" / "stochastic.py", OUT / "table4"]
    if run_r:
        cmd.append(find_rscript())
    run("part 2", cmd, "part2_stochastic_log.txt")
    for side in (("python", "r") if run_r else ("python",)):
        f = OUT / "table4" / f"stochastic_{side}.csv"
        if not f.exists():
            fail("part 2", f"{f.name} was not written")
            continue
        for msg in check_stochastic(pd.read_csv(f), side):
            fail("part 2", msg)


# --------------------------------------------------------------------------- part 3

def part3(reps=10000):
    log("Part 3: solver, tie, thread, GLM, effect and replication-driver tests")
    tests = ["test_solver.py", "test_bounds.py", "test_ties.py", "test_threads.py", "test_glm.py",
             "test_effect.py", "test_parity.py", "test_formula_dot.py", "test_docs.py",
             "test_replication.py", "test_tables.py", "test_revision5.py",
             "test_input_domains.py"]
    run("part 3", [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                   *[ROOT / "tests" / t for t in tests]], "part3_pytest_log.txt")
    log(f"Part 3b: coverage of effect intervals on fixed matched designs (Table 5), {reps} draws")
    run("part 3", [sys.executable, ROOT / "benchmark" / "inference" / "effect_coverage.py",
                   OUT / "table5", "--reps", reps], "part3_coverage_log.txt")


# --------------------------------------------------------------------------- part 4

def part4(sizes, timeout, repeats):
    log(f"Part 4: speed against R MatchIt, sizes {sizes}")
    bench = ROOT / "benchmark"
    rs = find_rscript()
    if rs and not r_preflight(rs, "part 4"):
        rs = None
    res = OUT / "table6"
    cmd = [sys.executable, bench / "run_benchmark.py", "--sizes", *sizes, "--threads", "1",
           "--repeats", repeats, "--timeout", timeout, "--results", res]
    cmd += ["--rscript", rs] if rs else ["--skip-r"]
    run("part 4", cmd, "part4_benchmark_log.txt")
    # a worker can fail inside a successful driver run: check every recorded cell
    f = res / "results.csv"
    if not f.exists():
        fail("part 4", "results.csv was not written")
        return
    df = pd.read_csv(f)
    methods = json.loads((bench / "methods.json").read_text())["methods"]
    for msg in check_speed(df, sizes, methods, bool(rs)):
        fail("part 4", msg)


# --------------------------------------------------------------------------- part 5

def validate_worker(o, n):
    """Require two complete steady calls and a credible matched count."""
    def valid(x, positive=True):
        return (type(x) in (int, float) and np.isfinite(float(x))
                and (x > 0 if positive else x >= 0))
    if not isinstance(o, dict):
        raise ValueError("expected a worker result object")
    if not valid(o.get("first_seconds")) or not valid(o.get("first_cpu"), False):
        raise ValueError("invalid first_seconds or first_cpu")
    st = o.get("steady_seconds")
    if not isinstance(st, list) or len(st) != 2 or not all(valid(x) for x in st):
        raise ValueError("expected two positive finite steady_seconds")
    cpu = o.get("steady_cpu")
    if not isinstance(cpu, list) or len(cpu) != 2 or not all(valid(x, False) for x in cpu):
        raise ValueError("expected two nonnegative finite steady_cpu times")
    matched = o.get("n_matched")
    if type(matched) is not int or not 1 <= matched <= n:
        raise ValueError("invalid n_matched")
    ratio = o["first_cpu"] / o["first_seconds"]
    median = float(np.median(st))
    if not np.isfinite(ratio) or not valid(median):
        raise ValueError("invalid timing summary")
    return dict(first_seconds=o["first_seconds"], steady_seconds=median,
                cpu_over_wall=ratio, matched=matched)


def part5(n):
    log(f"Part 5: fastmatchit on {n:,} units")
    bench = ROOT / "benchmark"
    result = OUT / f"table6_fastmatchit_n{n}.csv"
    result.unlink(missing_ok=True)
    data = run("part 5", [sys.executable, bench / "make_data.py", bench / "data_v2", n],
               "part5_data_log.txt")
    if data.returncode:
        fail("part 5", f"n={n} data generation failed")
        return
    spec = json.loads((bench / "methods.json").read_text())
    expected = set(("nearest nearest_caliper nearest_ratio2 nearest_replace nearest_exact "
                    "nearest_mahal optimal full quick subclass cem summary optimal_exact_blk "
                    "full_exact_blk full_caliper nearest_mahal_exact_blk").split())
    if not isinstance(spec.get("methods"), dict) or set(spec["methods"]) != expected:
        fail("part 5", f"n={n} invalid method grid, expected {sorted(expected)}")
        return
    rows = []
    for key in spec["methods"]:
        out = OUT / f"part5_{key}_{n}.json"
        out.unlink(missing_ok=True)
        r = run("part 5", [sys.executable, bench / "bench_py.py", bench / "data_v2" / f"sim_{n}.csv",
                           key, out, 2], f"part5_{key}_log.txt")
        if r.returncode:
            fail("part 5", f"n={n} {key} worker exited {r.returncode}")
            continue
        try:
            rows.append(dict(method=key, **validate_worker(json.loads(out.read_text()), n)))
        except (ValueError, TypeError, OSError, OverflowError) as exc:
            fail("part 5", f"n={n} {key}: {exc}")
            continue
        out.unlink()
        log(f"  {key:24s} first {rows[-1]['first_seconds']:8.2f} s, "
            f"steady {rows[-1]['steady_seconds']:8.2f} s")
    if not rows or len(rows) != len(spec["methods"]):
        fail("part 5", f"n={n} incomplete timing grid")
        return
    pd.DataFrame(rows).to_csv(result, index=False)


# --------------------------------------------------------------------------- stored results

def tables_only():
    """Tables 3 to 10, the numbers quoted in the text and Figure 3 from the stored results in
    benchmark/results_paper (LaTeX fragments in output/tables, data files beside them)."""
    log("Tables, quoted numbers and Figure 3 from stored results")
    sys.path.insert(0, str(ROOT / "benchmark"))
    from plot_paper_figure import draw
    import hashlib
    manifest = json.loads((ROOT / "replication" / "records.json").read_text(encoding="utf8"))
    for path, expected in manifest.items():
        if hashlib.sha256((ROOT / path).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Study record changed: {path}")
    draw(STORED, OUT / "figure3_speed.pdf")
    # the plotted observations of Figure 3 must equal the committed record
    pts = ROOT / "replication" / "figure3_points.csv"
    g = OUT / "figure3_points.csv"
    if not g.exists() or g.read_bytes() != pts.read_bytes().replace(b"\r\n", b"\n"):
        fail("figure", "plotted observations of Figure 3 differ from replication/figure3_points.csv")
    run("tables", [sys.executable, ROOT / "replication" / "make_tables.py", OUT / "tables",
                   "--stored", STORED], "tables_log.txt")
    direct = ROOT / "benchmark" / "head_to_head"
    subprocess.run([sys.executable, str(direct / "summarize.py"), str(direct / "recorded")],
                   cwd=OUT, check=True)
    for name in ["table10_direct.tex", "trials.csv"]:
        if (OUT / name).read_bytes().replace(b"\r\n", b"\n") != (direct / name).read_bytes().replace(b"\r\n", b"\n"):
            fail("direct comparison", name + " differs from the supplied record")
    # the regenerated files must equal the copies the manuscript includes
    ref = ROOT / "replication" / "tables"
    for f in sorted(ref.iterdir()):
        g = OUT / "tables" / f.name
        if not g.exists() or g.read_bytes() != f.read_bytes().replace(b"\r\n", b"\n"):
            fail("tables", f"{f.name} differs from the committed copy in replication/tables")
    for name, sub in [("table3_ledger_windows", "validation/windows/validation_ledger.csv"),
                      ("table3_summary_windows", "validation/windows/validation_summary.csv"),
                      ("table3_ledger_linux", "validation/linux/validation_ledger.csv"),
                      ("table3_summary_linux", "validation/linux/validation_summary.csv"),
                      ("table4_stochastic_python", "stochastic/stochastic_python.csv"),
                      ("table4_stochastic_r", "stochastic/stochastic_r.csv"),
                      ("table5_coverage", "inference/coverage.csv"),
                      ("table6_one_thread", "main_1thread/results.csv"),
                      ("table6_all_threads", "main_mt/results.csv"),
                      ("table6_cold_start", "cold_start/cold_start.csv"),
                      ("table7_22M", "big/results_big.csv"),
                      ("table8_regimes", "regimes/regimes.csv"),
                      ("table9_pylibs", "pylibs/results.csv"),
                      ("table9_pylibs_per_process", "pylibs/per_process.csv")]:
        f = STORED / sub
        if f.exists():
            shutil.copy(f, OUT / f"{name}.csv")
        else:
            fail("tables", f"missing stored file {sub}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-r", action="store_true", help="rebuild the R references in part 2")
    ap.add_argument("--quick", action="store_true", help="smaller sizes, minutes instead of hours")
    ap.add_argument("--tables-only", action="store_true", help="only rebuild tables and Figure 3")
    ap.add_argument("--parts", nargs="+", type=int, default=[1, 2, 3, 4, 5])
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    import fastmatchit
    if fastmatchit.__version__ != "0.1.11":
        raise RuntimeError("Use fastmatchit 0.1.11 for these replication materials.")
    info = dict(python=sys.version.split()[0], platform=platform.platform(),
                fastmatchit=fastmatchit.__version__, numpy=np.__version__, pandas=pd.__version__,
                started=time.strftime("%Y-%m-%d %H:%M"))
    t0 = time.time()
    if a.tables_only:
        tables_only()
    else:
        if 1 in a.parts:
            part1()
        if 2 in a.parts:
            part2(a.run_r)
        if 3 in a.parts:
            part3(2000 if a.quick else 10000)
        if 4 in a.parts:
            # R's full matching at 10,000 units takes about 140 s per call; a process makes a
            # first call and up to two steady calls, so the limit allows for all three
            part4([1000, 10000] if a.quick else [1000, 10000, 100000],
                  900 if a.quick else 1800, 1 if a.quick else 3)
        if 5 in a.parts:
            part5(100_000 if a.quick else 1_000_000)
    info["minutes"] = round((time.time() - t0) / 60, 1)
    info["failures"] = FAILURES
    (OUT / "session_info.json").write_text(json.dumps(info, indent=1))
    if FAILURES:
        log("FAILURES:\n  " + "\n  ".join(FAILURES))
        sys.exit(1)
    log(f"Done in {info['minutes']} minutes, no failures. Outputs in {OUT}")


if __name__ == "__main__":
    main()
