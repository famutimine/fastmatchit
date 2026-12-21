"""Generate the tables of the paper and the numbers quoted in its text from the stored results.

    python replication/make_tables.py OUTDIR [--stored benchmark/results_paper]

Writes one LaTeX fragment per table (table3_validation.tex ... table5_coverage.tex) and
numbers.tex, a list of \\newcommand macros for every result quoted in the abstract and the
text. The paper inputs these files, so a table or a quoted number cannot drift from the
stored results. Rounding rule for times: integers at 10 seconds and above, one decimal from 1
to 10 seconds, two decimals below 1 second.
"""
from __future__ import annotations

import argparse
import json
import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]


def sec(v):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return ""
    v = float(v)
    if v >= 1000:
        return f"{v:,.0f}".replace(",", "{,}")
    if v >= 10:
        return f"{v:.0f}"
    if v >= 1:
        return f"{v:.1f}"
    return f"{v:.2f}"


def ratio(v):
    v = float(v)
    return f"{v:.0f}" if v >= 10 else f"{v:.1f}"


def num(v):
    return f"{int(v):,}".replace(",", "{,}")


SPREAD = []
PAIRS = []


class Numbers:
    def __init__(self):
        self.d = {}

    def __setitem__(self, k, v):
        if not k.isalpha():
            raise ValueError(f"macro names must be letters only: {k}")
        self.d[k] = v

    def tex(self):
        return "\n".join(f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in sorted(self.d.items())) + "\n"


# ----------------------------------------------------------------------------- Table 3

FAMILY = [("nearest", "Nearest neighbor"), ("optimal", "Optimal pair"), ("full", "Full"),
          ("quick", "Generalized full"), ("cem", "Coarsened exact"), ("exact", "Exact"),
          ("subclass", "Subclassification")]
CATS = ["identical", "equal weights, other pairs", "tie at first divergence",
        "lower total distance", "equal total distance", "different retention",
        "error, same reason", "unresolved"]


def table3_validation(stored, N):
    led = pd.read_csv(stored / "validation" / "windows" / "validation_ledger.csv")
    lin = pd.read_csv(stored / "validation" / "linux" / "validation_ledger.csv")
    bad = set(led.category) - set(CATS)
    if bad:                     # e.g. an unchecked tie: the paper's ledgers must not have one
        raise SystemExit(f"unexpected categories in the ledger: {bad}")
    rows = []
    tot = {c: 0 for c in CATS}
    for key, label in FAMILY:
        g = led[led.method == key]
        cells = []
        for c in CATS:
            k = int((g.category == c).sum())
            tot[c] += k
            cells.append(str(k) if k else "")
        rows.append(f"{label} & " + " & ".join(cells) + f" & {len(g)} \\\\")
    rows.append("\\midrule")
    rows.append("Total & " + " & ".join(str(tot[c]) for c in CATS) + f" & {len(led)} \\\\")
    pairdist = led[(led.category == "equal weights, other pairs") &
                   led.balance_columns_differ.fillna("").str.contains("Pair")]
    N["NValCases"] = len(led)
    N["NIdentical"] = tot["identical"]
    N["NEqualWeights"] = tot["equal weights, other pairs"]
    N["NTies"] = tot["tie at first divergence"]
    N["NLower"] = tot["lower total distance"]
    N["NEqualTotal"] = tot["equal total distance"]
    N["NRetention"] = tot["different retention"]
    N["NSameError"] = tot["error, same reason"]
    N["NUnresolved"] = tot["unresolved"]
    N["NIdenticalLinux"] = int((lin.category == "identical").sum())
    N["NPairDistCases"] = len(pairdist)
    # exact R differences between the two candidate distances at the first divergent decision
    # of the tie cases (computed in R before serialization, tests/validation/r_ties.R)
    ties = led[led.category == "tie at first divergence"]
    if "div_r_d_difference" in ties:
        dd = ties.div_r_d_difference.abs()
        N["TieDiffMin"] = sci(dd.min(), 2)
        N["TieDiffMax"] = sci(dd.max(), 2)
    low = led[led.category == "lower total distance"]
    N["LowerMedianRatio"] = f"{low.total_ratio.median():.3f}"
    N["LowerMinRatio"] = f"{low.total_ratio.min():.4f}"
    eq = led[led.category == "equal total distance"]
    N["NEqualTotalSamePartition"] = int(eq.partition_identical.fillna(False).astype(bool).sum())
    gq = led[(led.dataset == "ggi") & (led.config == "quick")].iloc[0]
    N["GGIQuickWeightDiff"] = num(gq.n_differ)
    N["GGIQuickCompanionDiff"] = num(gq.n_companions_differ)
    gqa = led[(led.dataset == "ggi") & (led.config == "quick_ate")].iloc[0]
    N["GGIQuickATEWeightDiff"] = num(gqa.n_differ)
    body = "\n".join(rows)
    return rf"""\begin{{table}}[t!]
\centering
\footnotesize
\setlength{{\tabcolsep}}{{2.2pt}}
\begin{{tabular}}{{lrrrrrrrrr}}
\toprule
Method & Identical & Equal & Tie at & Lower & Equal & Different & Both & Un- & Total \\
 & & weights, & first & total & total & retention & error, & resolved & \\
 & & other pairs & divergence & distance & distance & & same reason & & \\
\midrule
{body}
\bottomrule
\end{{tabular}}
\caption{{\label{{tab:validation}} Comparison with \pkg{{MatchIt}}~4.8.2 on five datasets and 50
configurations per dataset (Windows~11), one category per configuration as defined in
Section~\ref{{sec:validation}}. ``Identical'' requires equal weights (to $10^{{-8}}$), equal pairs or
subclasses up to relabeling and equal balance tables (to $10^{{-6}}$), compared by row and column
name. In {N.d['NPairDistCases']} of the {tot['equal weights, other pairs']} ``equal weights, other
pairs'' configurations the standardized pair distance also differs. On Linux the identical count
is {N.d['NIdenticalLinux']}.}}
\end{{table}}
"""


# ----------------------------------------------------------------------------- Table 4

DSN = {"lalonde": "LaLonde", "lalonde_dw": "Experimental", "nuclearplants": "Nuclear plants"}


def table4_stochastic(stored, N):
    py = pd.read_csv(stored / "stochastic" / "stochastic_python.csv")
    r = pd.read_csv(stored / "stochastic" / "stochastic_r.csv")
    lines = []
    nseeds = None
    for ds, lab in DSN.items():
        for pkg, d in (("\\pkg{fastmatchit}", py), ("\\pkg{MatchIt}", r)):
            g = d[(d.dataset == ds) & (d.method == "genetic")]
            g = g[g.status.isna() | (g.status.astype(str) == "nan")] if "status" in g else g
            nseeds = len(g)

            def q(c):
                v = g[c].to_numpy(float)
                return f"{np.median(v):.3f} [{v.min():.3f}, {v.max():.3f}]"
            lines.append(f"{lab if pkg.endswith('fastmatchit}') else ''} & {pkg} & {q('max_abs_smd')} & "
                         f"{q('mean_abs_smd')} & {q('max_ecdf')} & {sec(g.seconds.median())} \\\\")
        lines.append("\\addlinespace")
    lines = lines[:-1]
    # descriptive differences in average mean |SMD| (Python minus R), no inference
    diffs = []
    for ds, lab in DSN.items():
        a = py[(py.dataset == ds) & (py.method == "genetic")].mean_abs_smd.mean()
        b = r[(r.dataset == ds) & (r.method == "genetic")].mean_abs_smd.mean()
        diffs.append(f"{lab} {a - b:+.3f}")
    N["GeneticSeeds"] = nseeds
    N["GeneticMeanDiffs"] = "; ".join(diffs).replace("+", "$+$").replace("-", "$-$")
    card = []
    for ds, lab in DSN.items():
        for tol in (0.1, 0.05, 0.01):
            a = py[(py.dataset == ds) & (py.method == "cardinality") & (np.isclose(py.setting.astype(float), tol))]
            b = r[(r.dataset == ds) & (r.method == "cardinality") & (np.isclose(r.setting.astype(float), tol))]
            fa = "error" if a.empty or str(a.iloc[0].get("status", "")).startswith("error") else \
                num(a.iloc[0].matched_treated + a.iloc[0].matched_control)
            fb = "error" if b.empty or str(b.iloc[0].get("status", "")).startswith("error") else \
                num(b.iloc[0].matched_treated + b.iloc[0].matched_control)
            card.append((lab, tol, fa, fb))
    same = all(c[2] == c[3] for c in card if c[2] != "error" and c[3] != "error")
    N["CardinalitySame"] = "yes" if same else "no"
    body = "\n".join(lines)
    return rf"""\begin{{table}}[t!]
\centering
\scriptsize
\setlength{{\tabcolsep}}{{3pt}}
\begin{{tabular}}{{llrrrr}}
\toprule
Dataset & Package & Largest $|\text{{SMD}}|$ & Mean $|\text{{SMD}}|$ & Largest eCDF & Time (s) \\
\midrule
{body}
\bottomrule
\end{{tabular}}
\caption{{\label{{tab:stochastic}} Genetic matching (1:1, population 100) over {nseeds} seeds per
package: median [minimum, maximum] over seeds of balance statistics after matching (covariate
rows only, selected by name), and median time per call. ``LaLonde'' is the \pkg{{MatchIt}}
version of the data and ``Experimental'' the experimental sample. The ranges describe the two
implementations on these datasets; no equivalence margin was set, so they are not a test of
equivalence or superiority.}}
\end{{table}}
""", card


# ----------------------------------------------------------------------------- Table 6

NAMES = {
    "nearest": "Nearest neighbor", "nearest_caliper": "Nearest neighbor, caliper 0.1",
    "nearest_ratio2": "Nearest neighbor, 2:1", "nearest_replace": "Nearest neighbor, with replacement",
    "nearest_exact": "Nearest neighbor within factor levels", "nearest_mahal": "Nearest neighbor, Mahalanobis",
    "nearest_mahal_exact_blk": "\\quad within 200 blocks", "optimal": "Optimal pair",
    "optimal_exact_blk": "\\quad within 200 blocks", "full": "Full",
    "full_exact_blk": "\\quad within 200 blocks", "full_caliper": "\\quad caliper 0.05",
    "quick": "Generalized full (quick)", "subclass": "Subclassification", "cem": "Coarsened exact",
    "summary": "\\fct{summary} after nearest neighbor",
}
ORDER = list(NAMES)


def table6_speed(stored, N):
    one = pd.read_csv(stored / "main_1thread" / "results.csv")
    mt = pd.read_csv(stored / "main_mt" / "results.csv")
    rerun = pd.read_csv(stored / "r_rerun" / "r_rerun.csv")
    n = 1_000_000
    lines = []
    for k in ORDER:
        a = one[(one.n == n) & (one.method == k)]
        b = mt[(mt.n == n) & (mt.method == k)]
        if not len(a):
            continue
        a, b = a.iloc[0], (b.iloc[0] if len(b) else None)
        st = str(a.get("r_status", ""))
        sp = ""
        if st == "ok":
            rcell = sec(a.r_first_seconds)
            sp = ratio(a.speedup_first)
        elif "memory" in st:
            rcell = "memory$^b$"
        elif st.startswith("not run"):
            rcell = "--$^b$"
        else:
            rcell = st
        if k == "nearest_mahal":
            rr = rerun[(rerun.n == n) & (rerun.method == k)]
            if len(rr) and rr.iloc[0].r_status != "ok":
                rcell = "limit$^a$"
        src = str(a.get("r_source", ""))
        mark = "$^c$" if st == "ok" and src.startswith("reused") else (
            "$^d$" if st == "ok" and src.startswith("follow") else "")
        lines.append(" & ".join([NAMES[k], sec(a.py_first_seconds), sec(a.py_steady_seconds),
                                 sec(b.py_first_seconds) if b is not None else "", rcell + mark, sp])
                     + " \\\\")
    ok = one[(one.n == n) & (one.r_status == "ok") & (one.method != "summary")]
    N["SpeedMin"] = ratio(ok.speedup_first.min())
    N["SpeedMax"] = ratio(ok.speedup_first.max())
    N["SpeedFactor"] = ratio(ok.set_index("method").loc["nearest_exact", "speedup_first"])
    # steady state at 1,000 and 10,000 units for the methods without a solver
    sm_ = one[one.n.isin([1000, 10000]) & (one.method.str.startswith("nearest")
                                            | one.method.isin(["quick", "subclass", "cem"]))]
    N["SteadySmallMin"] = f"{sm_.speedup_steady.min():.1f}"
    N["SteadySmallMax"] = f"{sm_.speedup_steady.max():.1f}"
    # first call after installation, when the compiled kernels are built and cached
    cs = pd.read_csv(stored / "cold_start" / "cold_start.csv")
    cs = cs[(cs["mode"] == "empty cache") & ~cs.method.isin(["quick", "subclass", "cem"])]
    N["ColdKernelMin"] = f"{cs.first_call_seconds.min():.1f}"
    N["ColdKernelMax"] = f"{cs.first_call_seconds.max():.1f}"
    modest = ok[ok.method.isin(["nearest_replace", "nearest_caliper", "quick", "subclass", "cem"])]
    N["SpeedModestMax"] = f"{modest.speedup_first.max():.1f}"
    # optimal and full matching at 10,000 units, where R finished
    t = one[one.n == 10000].set_index("method")
    N["TenKOptPy"] = f"{t.loc['optimal', 'py_first_seconds']:.2f}"
    N["TenKOptSteady"] = f"{t.loc['optimal', 'py_steady_seconds']:.3f}"
    N["TenKFullPy"] = f"{t.loc['full', 'py_first_seconds']:.2f}"
    N["TenKFullSteady"] = f"{t.loc['full', 'py_steady_seconds']:.3f}"
    rs = t.loc[["optimal_exact_blk", "full_exact_blk", "full_caliper"], "py_first_seconds"]
    N["TenKRestrMin"] = f"{rs.min():.2f}"
    N["TenKRestrMax"] = f"{rs.max():.2f}"
    sm = one[(one.n == n) & (one.method == "summary")].iloc[0]
    N["SpeedSummary"] = f"{sm.speedup_first:.2f}"
    mh = one[(one.n == n) & (one.method == "nearest_mahal")].iloc[0]
    N["MahalOneThread"] = sec(mh.py_first_seconds)
    mhm = mt[(mt.n == n) & (mt.method == "nearest_mahal")].iloc[0]
    N["MahalAllCPU"] = sec(mhm.py_first_seconds)
    N["MahalAllCPURatio"] = f"{mhm.py_cpu_ratio:.1f}"
    bk = mt[(mt.n == n) & (mt.method == "nearest_mahal_exact_blk")].iloc[0]
    N["MahalBlkAllCPU"] = sec(bk.py_first_seconds)
    N["MahalBlkOneThread"] = sec(one[(one.n == n) & (one.method == "nearest_mahal_exact_blk")]
                                 .iloc[0].py_first_seconds)
    # change of the first call with all logical CPUs relative to one thread, at the largest size
    f1 = one[one.n == n].set_index("method").py_first_seconds
    fm_ = mt[mt.n == n].set_index("method").py_first_seconds
    chg = (fm_ / f1 - 1).dropna() * 100
    N["MTReplaceFaster"] = f"{-chg['nearest_replace']:.1f}"
    rest = chg.drop(["nearest_mahal", "nearest_mahal_exact_blk", "nearest_replace"]).abs()
    N["MTOtherMax"] = f"{rest.max():.1f}"
    phrase = {"nearest": "nearest-neighbor matching", "nearest_caliper": "caliper matching",
              "nearest_ratio2": "2:1 matching", "nearest_exact": "matching within factor levels",
              "optimal": "optimal pair matching", "optimal_exact_blk": "blocked optimal matching",
              "full": "full matching", "full_exact_blk": "blocked full matching",
              "full_caliper": "full matching with a caliper", "quick": "generalized full matching",
              "subclass": "subclassification", "cem": "coarsened exact matching",
              "summary": "the balance summary"}
    N["MTOtherMaxMethod"] = phrase[rest.idxmax()]
    N["MaxCPURatio"] = f"{one.py_cpu_ratio.max():.2f}"
    pmax = one.loc[one.py_cpu_ratio.idxmax()]
    N["MaxCPURatioPySeconds"] = f"{pmax.py_first_seconds:.3f}"
    N["MaxCPURatioPyN"] = num(int(pmax.n))
    N["MaxCPURatioLong"] = f"{one[one.py_first_seconds >= 0.5].py_cpu_ratio.max():.2f}"
    rmax = one.loc[one.r_cpu_ratio.idxmax()]
    N["MaxCPURatioR"] = f"{rmax.r_cpu_ratio:.2f}"
    N["MaxCPURatioRSeconds"] = f"{rmax.r_first_seconds:.2f}"
    m5 = one[(one.n == 500000) & (one.method == "nearest_mahal")].iloc[0]
    rr5 = rerun[(rerun.n == 500000) & (rerun.method == "nearest_mahal")]
    if len(rr5) and rr5.iloc[0].r_status == "ok":
        N["MahalFiveR"] = sec(rr5.iloc[0].r_seconds)
        N["MahalFiveRatio"] = ratio(rr5.iloc[0].r_seconds / m5.py_first_seconds)
    N["MahalFivePy"] = sec(m5.py_first_seconds)
    # process-to-process spread of the first-call speedup where both programs ran three
    # processes (up to 100,000 units): every pairing of an R and a Python process
    sp_rows, pair_rows = [], []
    for _, r in one[(one.n <= 100000) & (one.r_status == "ok")].iterrows():
        p_ = np.array([float(x) for x in str(r.py_first_all).split()])
        q_ = np.array([float(x) for x in str(r.r_first_all).split()])
        if len(p_) < 2 or len(q_) < 2:
            continue
        lr = np.log(q_[:, None] / p_[None, :]).ravel()
        for i, qv in enumerate(q_):
            for j, pv in enumerate(p_):
                pair_rows.append(dict(n=int(r.n), method=r.method, r_process=i, python_process=j,
                                      r_first_seconds=qv, python_first_seconds=pv, ratio=qv / pv))
        sp_rows.append(dict(n=int(r.n), method=r.method, python_processes=len(p_),
                            r_processes=len(q_), ratio_min=float(np.exp(lr.min())),
                            ratio_median=float(np.exp(np.median(lr))),
                            ratio_max=float(np.exp(lr.max())),
                            python_first_median=float(np.median(p_))))
    sp = pd.DataFrame(sp_rows)
    SPREAD.append(sp)
    PAIRS.append(pd.DataFrame(pair_rows))
    # spread: for each cell whose Python first-call median is at least 0.1 s, the largest
    # factor by which one of the nine R-Python process pairings departs from the median of the
    # nine pairing ratios; the maximum over cells is quoted (a descriptive range, not an
    # interval: the nine pairings of three processes per program are dependent)
    long_ = sp[sp.python_first_median >= 0.1]
    spread = np.maximum(long_.ratio_max / long_.ratio_median, long_.ratio_median / long_.ratio_min)
    # rounded up, so that the quoted value is an upper bound
    N["SpeedSpread"] = f"{np.ceil(spread.max() * 100 - 1e-9) / 100:.2f}"
    N["SpeedSpreadCells"] = len(long_)
    # first calls at 1,000 units, where the comparison depends on the method
    s1 = one[one.n == 1000].set_index("method")
    rfast = s1[s1.speedup_first < 1].index
    N["SmallRFaster"] = len(rfast)
    N["SmallPyFaster"] = int((s1.speedup_first > 1).sum())
    N["SmallNearestFamilyR"] = int(sum(m.startswith("nearest") for m in rfast))
    N["SmallNearestPy"] = sec(s1.loc["nearest", "py_first_seconds"])
    N["SmallNearestR"] = sec(s1.loc["nearest", "r_first_seconds"])
    N["SmallFullPy"] = sec(s1.loc["full", "py_first_seconds"])
    N["SmallFullR"] = sec(s1.loc["full", "r_first_seconds"])
    N["SmallCEMPy"] = f"{s1.loc['cem', 'py_first_seconds']:.4f}"
    N["SmallCEMR"] = sec(s1.loc["cem", "r_first_seconds"])
    body = "\n".join(lines)
    return rf"""\begin{{table}}[t!]
\centering
\footnotesize
\setlength{{\tabcolsep}}{{4pt}}
\begin{{tabular}}{{lrrrrr}}
\toprule
 & \multicolumn{{3}}{{c}}{{\pkg{{fastmatchit}}}} & \pkg{{MatchIt}} & Speed- \\
\cmidrule(lr){{2-4}}
 & first, & steady, & first, & first & up \\
Method & 1 thread & 1 thread & all CPUs & & \\
\midrule
{body}
\bottomrule
\end{{tabular}}
\caption{{\label{{tab:speed}} Time in seconds at 1{{,}}000{{,}}000 units (280{{,}}132 treated):
medians over three fresh processes for \pkg{{fastmatchit}}; one process for \pkg{{MatchIt}}, so no
estimate of its process-to-process variation is available at this size. ``First'' is the first
call in a new process (after import), ``steady'' the median of the later calls. Times are
rounded to integers from 10 seconds, one decimal from 1 to 10 and two decimals below 1.
$^a$The \pkg{{MatchIt}} process was stopped at its three-hour limit (``limit'') before the call
finished; the call duration is not known more precisely. Speedups: first-call ratios.
$^b$\pkg{{MatchIt}} ran out of memory (``memory'') at 100{{,}}000 units, where it allocates the
dense $n_1 \times n_0$ distance matrix (14.9~GiB) even with exact matching on 200 blocks, so larger
sizes were not attempted (``--'').
$^c$A single \pkg{{MatchIt}} process from an earlier session on the same data, computer and
package versions (run of 16 December 2026), reused rather than rerun.
$^d$A single process from a follow-up run after a fix to the \proglang{{R}} output script.}}
\end{{table}}
"""


# ----------------------------------------------------------------------------- Table 7

BIG = {"nearest": "Nearest neighbor, 1:1", "nearest_caliper": "Nearest, caliper 0.1",
       "nearest_ratio2": "Nearest, 2:1", "nearest_replace": "Nearest, with replacement",
       "nearest_exact": "Nearest within factor levels",
       "nearest_mahvars3": "Nearest, Mahalanobis (3 covariates)", "optimal": "Optimal pair",
       "full": "Full", "quick": "Generalized full (quick)", "subclass": "Subclassification",
       "exact": "Exact (4 covariates)", "cem": "Coarsened exact",
       "summary": "\\fct{summary}", "estimate_effect": "\\fct{estimate\\_effect}"}


def table7_big(stored, N):
    d = pd.read_csv(stored / "big" / "results_big.csv")
    order = list(BIG)
    d["o"] = d.method.map({k: i for i, k in enumerate(order)})
    d = d.sort_values("o")
    rows = []
    times = []
    for _, r in d.iterrows():
        extra = r.method in ("summary", "estimate_effect")
        t = r.extra_seconds if extra else r.match_seconds
        inc = r.extra_incremental_gb if extra else r.match_incremental_gb
        times.append(t)
        if r.status != "ok":
            rows.append(f"{BIG[r.method]} & \\multicolumn{{4}}{{l}}{{{r.status}}} \\\\")
            continue
        m = "" if extra else num(r.n_matched)
        rows.append(f"{BIG[r.method]} & {t:.0f} & {m} & {r.peak_memory_gb:.1f} & {inc:.1f} \\\\")
    N["BigTimeMin"] = f"{min(times):.0f}"
    N["BigTimeMax"] = f"{max(times):.0f}"
    N["BigPeak"] = f"{d.peak_memory_gb.max():.1f}"
    N["BigIncMax"] = f"{np.nanmax(np.r_[d.match_incremental_gb, d.extra_incremental_gb]):.1f}"
    ee = d[d.method == "estimate_effect"].iloc[0]
    N["BigEffect"] = f"{ee.effect:.4f}"
    N["BigEffectSE"] = f"{ee.effect_se:.4f}"
    N["BigEffectVcov"] = str(ee.get("effect_vcov", "cluster"))
    N["BigEffectSeconds"] = f"{ee.extra_seconds:.0f}"
    N["BigFullSeconds"] = f"{d[d.method == 'full'].match_seconds.iloc[0]:.0f}"
    ps = d[~d.method.isin(["exact", "cem", "full", "summary", "estimate_effect"])].match_seconds
    N["BigScoreMin"] = f"{ps.min():.0f}"
    N["BigScoreMax"] = f"{ps.max():.0f}"
    N["BigSummarySeconds"] = f"{d[d.method == 'summary'].extra_seconds.iloc[0]:.0f}"
    body = "\n".join(rows)
    return rf"""\begin{{table}}[t!]
\centering
\footnotesize
\begin{{tabular}}{{lrrrr}}
\toprule
Configuration & Time (s) & Matched units & \multicolumn{{2}}{{c}}{{Resident memory (GiB)}} \\
 & & & process peak & added in call \\
\midrule
{body}
\bottomrule
\end{{tabular}}
\caption{{\label{{tab:big}} \pkg{{fastmatchit}} on 22{{,}}000{{,}}000 units (2{{,}}000{{,}}000 treated)
with 20 covariates, one run per configuration. Times for \fct{{summary}} and
\fct{{estimate\_effect}} exclude the preceding \fct{{matchit}} call; \fct{{estimate\_effect}} used its
default CR2 standard error. Memory is the resident set
size sampled every 50 milliseconds, so short peaks between samples can be missed; it is a
measurement, not a guaranteed upper bound.}}
\end{{table}}
"""


# ----------------------------------------------------------------------------- Table 8

REG = {"baseline_seed1": "Baseline, seed 1", "baseline_seed2": "Baseline, seed 2",
       "baseline_seed3": "Baseline, seed 3", "treated_10pct": "8\\% treated",
       "treated_50pct": "48\\% treated", "poor_overlap": "Poor overlap",
       "tied_scores": "Tied scores", "factor_500": "500-level factor",
       "mahal_20_covariates": "20 covariates", "scarce_controls": "Scarce controls (1.2:1)"}


def table8_regimes(stored, N):
    d = pd.read_csv(stored / "regimes" / "regimes.csv")
    big = d[d.n == 1000000].pivot_table(index="regime", columns="method", values="steady_seconds")
    small = d[d.n == 100000].pivot_table(index="regime", columns="method", values="steady_seconds")
    tr = d[d.n == 1000000].groupby("regime").treated.first()
    rows = []
    for k, lab in REG.items():
        rows.append(f"{lab} & {tr[k] / 1e6 * 100:.0f} & " + " & ".join(
            sec(big.loc[k, m]) for m in ["nearest", "nearest_exact_factor", "optimal", "full",
                                         "full_caliper", "quick", "cem"])
            + f" & {sec(small.loc[k, 'nearest_mahal'])} \\\\")
    N["RegimeRuns"] = len(d)
    N["RegimeRoundsMax"] = int(d.rounds_max.max())
    N["RegimeEdgesMax"] = f"{d.graph_edges_per_unit.max():.1f}"
    N["TiedNearest"] = sec(big.loc["tied_scores", "nearest"])
    N["TiedFull"] = sec(big.loc["tied_scores", "full"])
    N["BaseNearest"] = sec(big.loc["baseline_seed1", "nearest"])
    N["BaseFull"] = sec(big.loc["baseline_seed1", "full"])
    N["MahalTwenty"] = sec(small.loc["mahal_20_covariates", "nearest_mahal"])
    N["MahalBase"] = sec(small.loc["baseline_seed1", "nearest_mahal"])
    N["CEMTwenty"] = sec(big.loc["mahal_20_covariates", "cem"])
    N["CEMBase"] = sec(big.loc["baseline_seed1", "cem"])
    slow = small.loc[["scarce_controls", "treated_50pct", "poor_overlap", "tied_scores"], "nearest_mahal"]
    N["MahalFewTreated"] = sec(small.loc["treated_10pct", "nearest_mahal"])
    N["MahalSlowMin"] = sec(slow.min())
    N["MahalSlowMax"] = sec(slow.max())
    body = "\n".join(rows)
    return rf"""\begin{{table}}[t!]
\centering
\footnotesize
\setlength{{\tabcolsep}}{{3.5pt}}
\begin{{tabular}}{{lrrrrrrrrr}}
\toprule
Regime & \% & \multicolumn{{7}}{{c}}{{1{{,}}000{{,}}000 units, seconds}} & 100{{,}}000 \\
\cmidrule(lr){{3-9}}
 & treated & Nearest & Within & Optimal & Full & Full, & Quick & CEM & Mahala- \\
 & & & factor & pair & & caliper & & & nobis \\
\midrule
{body}
\bottomrule
\end{{tabular}}
\caption{{\label{{tab:regimes}} \pkg{{fastmatchit}} across data regimes, one thread: time of the
second call in a fresh process. The regimes are described in Section~\ref{{sec:scale}}; each
changes one or two features of the simulation, and the realized sample differs between
regimes. ``Within factor'': nearest neighbor within the levels of the factor. Mahalanobis
matching uses all covariates (6, or 20) and was run at 100{{,}}000 units only.}}
\end{{table}}
"""


# ----------------------------------------------------------------------------- Table 9

LIBS = [("fastmatchit", "\\pkg{fastmatchit}"), ("pymatchit-causal", "\\pkg{pymatchit-causal}"),
        ("cohortmatch", "\\pkg{cohortmatch}"), ("psmpy", "\\pkg{psmpy}"),
        ("pysmatch", "\\pkg{pysmatch}"), ("causalml", "\\pkg{causalml}"),
        ("match-stream", "\\pkg{match-stream}")]


def stderr_text(stored, lib, n, key="nearest"):
    """Error output of the first process of a cell, from the stored archives."""
    import tarfile
    for arc in ("pylibs_stderr.tgz", "match_stream_stderr.tgz"):
        f = stored / "pylibs" / arc
        if not f.exists():
            continue
        with tarfile.open(f) as t:
            for m in t.getmembers():
                if m.name.endswith(f"{lib}_{key}_{n}_p0.stderr.txt"):
                    return t.extractfile(m).read().decode("utf-8", "replace")
    return ""


def table9_pylibs(stored, N):
    d = pd.read_csv(stored / "pylibs" / "results.csv")
    env = json.loads((stored / "pylibs" / "environment.json").read_text())
    rows = []
    for n in (10000, 100000):
        for lib, lab in LIBS:
            g = d[(d.n == n) & (d.library == lib) & (d.method == "nearest")]
            if g.empty:
                continue
            r = g.iloc[0]
            if r.status != "ok":
                st = str(r.status)
                if st.startswith("failed"):
                    st = "failed"
                elif st.startswith("not attempted"):
                    st = "not attempted"
                rows.append(f"{num(n)} & {lab} & \\multicolumn{{6}}{{l}}{{{st}}} \\\\")
                continue
            vs = str(r.get("vs_R", ""))
            agree = "identical" if vs.startswith("identical") else ("same up to scale" if "constant" in vs
                                                                    else "differ")
            rows.append(f"{num(n)} & {lab} & {sec(r.first_seconds)} & {sec(r.steady_seconds)} & "
                        f"{num(r.n_treated_matched)} & {num(r.n_control_matched)} & "
                        f"{r.max_abs_smd:.3f} & {agree} \\\\")
        rows.append("\\addlinespace")
    rows = rows[:-1]
    pp = stored / "pylibs" / "per_process.csv"
    N["NoExitRecords"] = int((pd.read_csv(pp, dtype=str, keep_default_na=False).exit_code == "").sum())
    vers = ", ".join(f"\\pkg{{{k}}}~{env[k]}" for k, _ in LIBS
                     if env.get(k) and "not installed" not in str(env[k]))
    N["PylibsVersions"] = vers
    # figures quoted in Section 6.4
    ok = d[d.status == "ok"]
    near100 = ok[(ok.n == 100000) & (ok.method == "nearest")]
    N["PylibsDoneHundredK"] = len(near100)
    oth = near100[~near100.library.isin(["fastmatchit", "match-stream"])]
    N["PylibsOtherFirstMin"] = f"{oth.first_seconds.min():.0f}"
    N["PylibsOtherFirstMax"] = f"{oth.first_seconds.max():.0f}"
    N["PylibsFMNearestFirst"] = f"{near100[near100.library == 'fastmatchit'].first_seconds.iloc[0]:.2f}"
    N["PylibsMSNearestFirst"] = f"{near100[near100.library == 'match-stream'].first_seconds.iloc[0]:.1f}"
    ms = ok[ok.library == "match-stream"]
    score = ms[ms.method.isin(["nearest", "nearest_caliper", "nearest_ratio2", "nearest_replace",
                               "nearest_exact"])]
    N["MSScoreFirstMin"] = f"{score.first_seconds.min():.2f}"
    N["MSScoreFirstMax"] = f"{score.first_seconds.max():.2f}"
    N["MSScoreSteadyMin"] = f"{score.steady_seconds.min():.3f}"
    N["MSScoreSteadyMax"] = f"{score.steady_seconds.max():.3f}"
    N["MSConfigs"] = ms.method.nunique()
    N["MSCells"] = len(ms)
    N["MSIdentical"] = int(ms.vs_R.astype(str).str.startswith("identical").sum())
    fmk = ok[ok.library == "fastmatchit"]
    for lab, key in (("CEM", "cem"), ("Mahal", "nearest_mahal")):
        a_ = ms[(ms.n == 100000) & (ms.method == key)].iloc[0]
        b_ = fmk[(fmk.n == 100000) & (fmk.method == key)].iloc[0]
        N[f"MS{lab}First"] = f"{a_.first_seconds:.3f}" if lab == "CEM" else f"{a_.first_seconds:.2f}"
        N[f"MS{lab}Steady"] = f"{a_.steady_seconds:.3f}"
        N[f"FM{lab}First"] = f"{b_.first_seconds:.3f}" if lab == "CEM" else f"{b_.first_seconds:.2f}"
        N[f"FM{lab}Steady"] = f"{b_.steady_seconds:.3f}"
    if pp.exists():
        q0 = pd.read_csv(pp)
        q0 = q0[(q0.library == "match-stream") & (q0.status == "ok")]
        r0 = q0.loc[q0.first_seconds.idxmax()]
        N["MSFirstMaxProcess"] = f"{r0.first_seconds:.2f}"
        N["MSFirstMaxN"] = num(int(r0.n))
    if pp.exists():
        q = pd.read_csv(pp)
        q = q[q.status == "ok"]
        g = q.groupby(["library", "method", "n"]).weights_sha256.nunique()
        N["PylibsCells"] = len(g)
        N["PylibsCellsSame"] = int((g == 1).sum())
        diff = g[g > 1].reset_index()
        N["PylibsCellsDiffer"] = len(diff)
        # every cell of Table 9 (nearest neighbor) must be the same design in all processes
        assert (g.xs("nearest", level="method") == 1).all()
    body = "\n".join(rows)
    return rf"""\begin{{table}}[t!]
\centering
\footnotesize
\setlength{{\tabcolsep}}{{3.5pt}}
\begin{{tabular}}{{rlrrrrrl}}
\toprule
$n$ & Package & First (s) & Steady (s) & Treated & Controls & Largest & Weights \\
 & & & & matched & matched & $|\text{{SMD}}|$ & vs.\ \pkg{{MatchIt}} \\
\midrule
{body}
\bottomrule
\end{{tabular}}
\caption{{\label{{tab:pylibs}} 1:1 nearest neighbor matching without replacement on a logistic
propensity score, using the settings in Appendix~\ref{{app:pylibs}}, with the same protocol
for every package: three fresh processes per cell, the first call and up to two later calls
timed in each, medians over processes. Versions: {vers}. ``Identical'': largest absolute
weight difference from \pkg{{MatchIt}} below $10^{{-8}}$. ``Same up to scale'': the same matched
units with weights proportional within groups. ``Largest $|$SMD$|$'': largest absolute
standardized mean difference over the covariates and factor levels, each divided by its sample
standard deviation among the treated, binary indicators included (the balance tables of
\pkg{{MatchIt}} use the Bernoulli variance for binary variables, so values can differ slightly; a single maximum does not show which covariate produces it). Matched counts, balance and weights are those
of the last process; in every cell shown, all three processes returned the same weights. At
100{{,}}000 units \pkg{{cohortmatch}} declined the dense computation by design (its estimate,
16~GB, exceeds its configured limit of 4~GB), whereas \pkg{{psmpy}} failed to allocate a 14.9~GiB
array; a blank steady time means that the first call exceeded the 60-second budget for repeated
calls. The packages differ in score model details, ordering, calipers and weights, so the table
compares workflows, not algorithms, and does not rank the packages.}}
\end{{table}}
"""


# ----------------------------------------------------------------------------- Table 5

COV = {"lalonde_full": "LaLonde, full, ATT", "lalonde_full_het": "\\quad heteroskedastic errors",
       "lalonde_full_ate": "LaLonde, full, ATE", "lalonde_nearest": "LaLonde, 1:1 nearest, ATT",
       "sim_full": "Poor overlap, full, ATT", "sim_full_het": "\\quad heteroskedastic errors",
       "support_1": "40 pairs, 1 control at $x=1$", "support_2": "\\quad 2 controls at $x=1$",
       "support_10": "\\quad 10 controls at $x=1$", "support_20": "\\quad 20 controls at $x=1$"}


def table5_coverage(stored, N):
    d = pd.read_csv(stored / "inference" / "coverage.csv").set_index("key")
    rows = []
    for k, lab in COV.items():
        r = d.loc[k]
        if k == "support_1":
            rows.append("\\addlinespace")
        cr2 = (f"{100 * r.cr2_coverage:.1f}" if r.public_inference == "available"
               else "withheld$^a$")
        rows.append(f"{lab} & {num(r.n)} & {int(r.clusters)} & {r.ess:.0f} & {r.exact_sd:.3f} & "
                    f"{r.hc1_rms_se:.3f} & {100 * r.hc1_coverage:.1f} & {r.cr2_rms_se:.3f} & "
                    f"{r.cr2_df:.1f} & {cr2} \\\\")
    main = d[~d.index.str.startswith("support")]
    full = main[main.index.str.contains("full")]
    N["CovReps"] = num(main.reps.iloc[0])
    N["CovHCOneMin"] = f"{100 * full.hc1_coverage.min():.1f}"
    N["CovHCOneMax"] = f"{100 * full.hc1_coverage.max():.1f}"
    N["CovCRTwoMin"] = f"{100 * full.cr2_coverage.min():.1f}"
    N["CovCRTwoMax"] = f"{100 * full.cr2_coverage.max():.1f}"
    N["CovLalondeHCOne"] = f"{100 * d.loc['lalonde_full'].hc1_coverage:.1f}"
    N["CovLalondeCRTwo"] = f"{100 * d.loc['lalonde_full'].cr2_coverage:.1f}"
    shrink = 1 - full.hc1_rms_se / full.exact_sd
    N["CovHCOneShrinkMin"] = f"{100 * shrink.min():.0f}"
    N["CovHCOneShrinkMax"] = f"{100 * shrink.max():.0f}"
    N["CovMCSE"] = f"{100 * np.sqrt(0.95 * 0.05 / main.reps.iloc[0]):.2f}"
    s1 = d.loc["support_1"]
    N["CovSupportReps"] = num(s1.reps)
    N["CovSupportOneCover"] = f"{100 * s1.cr2_coverage:.1f}"
    N["CovSupportOneLost"] = f"{100 * s1.cr2_lost_share:.1f}"
    N["CovSupportTwoCover"] = f"{100 * d.loc['support_2'].cr2_coverage:.1f}"
    N["CovSupportTwoDf"] = f"{d.loc['support_2'].cr2_df:.2f}"
    N["CovLalondeATEDf"] = f"{d.loc['lalonde_full_ate'].cr2_df:.1f}"
    N["CovLalondeATECover"] = f"{100 * d.loc['lalonde_full_ate'].cr2_coverage:.1f}"
    body = "\n".join(rows)
    return rf"""\begin{{table}}[t!]
\centering
\footnotesize
\setlength{{\tabcolsep}}{{2.8pt}}
\begin{{tabular}}{{lrrrrrrrrr}}
\toprule
Design & $n$ & Sub- & ESS & True & \multicolumn{{2}}{{c}}{{HC1, normal}} & \multicolumn{{3}}{{c}}{{CR2, $t$}} \\
\cmidrule(lr){{6-7}} \cmidrule(lr){{8-10}}
 & & classes & & SD & RMS SE & cover \% & RMS SE & df & cover \% \\
\midrule
{body}
\bottomrule
\end{{tabular}}
\caption{{\label{{tab:coverage}} Conditional coverage of nominal 95\% intervals with the matched
design held fixed. Upper block: four matched designs (LaLonde full matching for the ATT and for
the ATE, LaLonde 1:1 nearest neighbor, simulated full matching) and six design and error
combinations, {N.d['CovReps']} outcome vectors each, from $y = 2T + g(X) + \varepsilon$, a model the
interacted regression contains ($g$: standardized age for LaLonde, the first covariate in the
simulation). Errors are normal with standard deviation 1, or, in the heteroskedastic rows,
$\exp(0.5\,z_{{\text{{age}}}})$ times 1.5 for treated units (LaLonde) and $\exp(0.5\,x_1)$ (simulation).
Lower block: 40 fixed pairs with 20 treated and 1 to 20 controls at $x = 1$, $y = 2T + \varepsilon$,
{N.d['CovSupportReps']} vectors with a common seed. ``True SD'': exact standard deviation of the
estimate given the design; ``RMS SE'': square root of the mean estimated variance. Monte Carlo
standard error of a coverage near 95\%: {N.d['CovMCSE']} percentage points (upper block). ESS:
effective sample size of the matching weights of all matched units. $^a$CR2 misses
{N.d['CovSupportOneLost']}\% of the variance here and \fct{{estimate\_effect}} returns the estimate
without inference; the withheld interval would have covered {N.d['CovSupportOneCover']}\%. The
studies do not cover confounding, misspecified outcome models, random estimation targets or the
variability added by rematching.}}
\end{{table}}
"""


def sci(v, digits=3):
    """LaTeX scientific notation, e.g. 3.50 \\times 10^{-6}."""
    m, e = f"{v:.{digits - 1}e}".split("e")
    return f"{m} \\times 10^{{{int(e)}}}".replace("-", "-")


def certificates(stored, N):
    """Quantities of the dense constrained full-matching example of Section 3.4, from the
    stored solver record (benchmark/certificates/flow_example.py)."""
    r = json.loads((stored / "certificates" / "flow_example.json").read_text())
    N["FlowExCost"] = sci(r["objective"], 2)
    N["FlowExBound"] = sci(r["lower_bound"], 2)
    N["FlowExGap"] = sci(r["duality_gap"], 2)
    N["FlowExAllowance"] = sci(r["allowance"], 3)
    N["FlowExRange"] = f"10^{{{round(np.log10(r['largest_distance'] / r['smallest_positive_distance']))}}}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--stored", default=str(ROOT / "benchmark" / "results_paper"))
    a = ap.parse_args()
    stored = pathlib.Path(a.stored)
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    N = Numbers()
    certificates(stored, N)
    (out / "table3_validation.tex").write_text(table3_validation(stored, N), encoding="utf-8", newline="\n")
    N["NLowerOrEqual"] = int(N.d["NLower"]) + int(N.d["NEqualTotal"])
    N["NTieOrWeights"] = int(N.d["NEqualWeights"]) + int(N.d["NTies"])
    t3, card = table4_stochastic(stored, N)
    (out / "table4_stochastic.tex").write_text(t3, encoding="utf-8", newline="\n")
    pd.DataFrame(card, columns=["dataset", "tols", "fastmatchit", "MatchIt"]).to_csv(lineterminator="\n", path_or_buf=
        out / "cardinality_sizes.csv", index=False)
    (out / "table6_speed.tex").write_text(table6_speed(stored, N), encoding="utf-8", newline="\n")
    SPREAD[0].to_csv(out / "speed_process_spread.csv", index=False, lineterminator="\n", float_format="%.10g")
    PAIRS[0].to_csv(out / "speed_process_pairings.csv", index=False, lineterminator="\n", float_format="%.10g")
    (out / "table7_big.tex").write_text(table7_big(stored, N), encoding="utf-8", newline="\n")
    (out / "table8_regimes.tex").write_text(table8_regimes(stored, N), encoding="utf-8", newline="\n")
    (out / "table9_pylibs.tex").write_text(table9_pylibs(stored, N), encoding="utf-8", newline="\n")
    (out / "table5_coverage.tex").write_text(table5_coverage(stored, N), encoding="utf-8", newline="\n")
    (out / "numbers.tex").write_text(N.tex(), encoding="utf-8", newline="\n")
    print(N.tex())


if __name__ == "__main__":
    main()
