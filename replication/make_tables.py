"""Generate the tables of the paper and the numbers quoted in its text from the stored results.

    python replication/make_tables.py OUTDIR [--stored benchmark/results_paper]

Writes Tables 3 through 10 and numerical macros. Table 10 is built by the direct comparison script.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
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
        "error, same reason", "replayed tie", "unresolved"]


def table3_validation(stored, N):
    led = pd.read_csv(stored / "validation" / "windows" / "validation_ledger.csv")
    lin = pd.read_csv(stored / "validation" / "linux" / "validation_ledger.csv")
    bad = (set(led.category) | set(lin.category)) - (set(CATS) - {"unresolved"})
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
    N["NReplay"] = tot["replayed tie"]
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
    categories = ["Identical", "Equal weights, other pairs", "Tie at first divergence",
                  "Lower total distance", "Equal total distance", "Different retention",
                  "Same error", "Replayed tie", "Unresolved", "Total"]
    data = [line.rstrip("\\").split("&")[1:] for line in rows if "&" in line]
    body = "\n".join(label + " & " + " & ".join(v.strip() or "0" for v in values) + r" \\"
                     for label, values in zip(categories, zip(*data), strict=True))
    return rf"""\begin{{table}}[tbp]
\centering
\footnotesize
\setlength{{\tabcolsep}}{{4pt}}
\begin{{tabular}}{{lrrrrrrrr}}
\toprule
Outcome & NN & Pair & Full & Quick & CEM & Exact & Subclass & Total \\
\midrule
{body}
\bottomrule
\end{{tabular}}
\caption{{\label{{tab:validation}} NN denotes nearest neighbor, Pair optimal pair, Quick generalized full, CEM coarsened exact and Subclass subclassification. Comparison with \pkg{{MatchIt}}~4.8.2 on five datasets and 50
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
                         f"{q('mean_abs_smd')} & {q('max_ecdf')} \\\\")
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
\footnotesize
\setlength{{\tabcolsep}}{{3pt}}
\begin{{tabular}}{{llrrr}}
\toprule
Dataset & Package & Largest $|\text{{SMD}}|$ & Mean $|\text{{SMD}}|$ & Largest eCDF \\
\midrule
{body}
\bottomrule
\end{{tabular}}
\caption{{\label{{tab:stochastic}} Genetic matching (1:1, population 100) over {nseeds} seeds per
package: median [minimum, maximum] over seeds of balance statistics after matching (covariate
rows only, selected by name). ``LaLonde'' is the \pkg{{MatchIt}}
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
    lines = []
    for frame in (one, mt):
        expected = {(m, n) for m in ORDER for n in [1000, 10000, 100000, 500000, 1000000]}
        if len(frame) != len(expected) or set(zip(frame.method, frame.n)) != expected:
            raise ValueError("Incomplete scaling grid")
        for row in frame.itertuples():
            for mode, count in (("first", 3), ("steady", 6)):
                values = np.array([float(v) for v in getattr(row, f"py_{mode}_all").split()])
                reported = getattr(row, f"py_{mode}_seconds")
                if (row.py_status != "ok" or len(values) != count or
                        not np.all(np.isfinite(values) & (values > 0)) or
                        not np.isclose(np.median(values), reported, rtol=0, atol=0.000051)):
                    raise ValueError((row.method, row.n, mode))
    for k in ORDER:
        first, multi = [d[(d.n == 1000000) & (d.method == k)].iloc[0] for d in (one, mt)]
        lines.append(" & ".join([NAMES[k], sec(first.py_first_seconds),
                                 sec(first.py_steady_seconds), sec(multi.py_first_seconds)]) + r" \\")
    body = "\n".join(lines)
    return rf"""\begin{{table}}[tbp]
\centering
\footnotesize
\begin{{tabular}}{{lrrr}}
\toprule
 & \multicolumn{{2}}{{c}}{{One thread}} & All CPUs \\
\cmidrule(lr){{2-3}}\cmidrule(lr){{4-4}}
Method & First (s) & Steady (s) & First (s) \\
\midrule
{body}
\bottomrule
\end{{tabular}}
\caption{{\label{{tab:speed}} \pkg{{fastmatchit}} at one million units (280{{,}}132 treated).
First is the median of three first calls after import. Steady is the median of the six
later measurements. All CPUs allows up to 12 logical CPUs.}}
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
        m = "n/a" if extra else num(r.n_matched)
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
Configuration & Time (s) & Matched units & Peak (GiB) & Increase (GiB) \\
\midrule
{body}
\bottomrule
\end{{tabular}}
\caption{{\label{{tab:big}} \pkg{{fastmatchit}} on 22{{,}}000{{,}}000 units (2{{,}}000{{,}}000 treated)
with 20 covariates, one run per configuration. Times for \fct{{summary}} and
\fct{{estimate\_effect}} exclude the preceding \fct{{matchit}} call; \fct{{estimate\_effect}} used its
default CR2 standard error. Peak is the Windows peak working set of the process.
Increase is relative to the start of the call, sampled every 50 milliseconds.
Short spikes may escape sampling. Counts apply only to matching calls.}}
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
 & & \multicolumn{{7}}{{c}}{{One million units (s)}} & 100{{,}}000 (s) \\
\cmidrule(lr){{3-9}}\cmidrule(lr){{10-10}}
Regime & Treated & NN & Within & Optimal & Full & Full, & Quick & CEM & Mahal. \\
 & (\%) & & factor & pair & & caliper & & & \\
\midrule
{body}
\bottomrule
\end{{tabular}}
\caption{{\label{{tab:regimes}} \pkg{{fastmatchit}} across data regimes, one thread: time of the
second call in a fresh process. The regimes are described in Section~\ref{{sec:scale}}; each
changes one or two features of the simulation, and the realized sample differs between
regimes. NN denotes nearest neighbor and Mahal. denotes Mahalanobis. ``Within factor'': nearest neighbor within the levels of the factor. Mahalanobis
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
                rows.append(f"{num(n)} & {lab} & \\multicolumn{{4}}{{l}}{{{st}}} \\\\")
                continue
            vs = str(r.get("vs_R", ""))
            agree = "identical" if vs.startswith("identical") else ("same up to scale" if "constant" in vs
                                                                    else "differ")
            rows.append(f"{num(n)} & {lab} & "
                        f"{num(r.n_treated_matched)} & {num(r.n_control_matched)} & "
                        f"{r.max_abs_smd:.3f} & {agree} \\\\")
        rows.append("\\addlinespace")
    rows = rows[:-1]

    body = "\n".join(rows)
    return rf"""\begin{{table}}[t!]
\centering
\footnotesize
\setlength{{\tabcolsep}}{{3.5pt}}
\begin{{tabular}}{{rlrrrl}}
\toprule
 & & \multicolumn{{2}}{{c}}{{Matched units}} & Maximum & Weights vs. \\
\cmidrule(lr){{3-4}}
$n$ & Package & Treated & Controls & $|\text{{SMD}}|$ & \pkg{{MatchIt}} \\
\midrule
{body}
\bottomrule
\end{{tabular}}
\caption{{\label{{tab:pylibs}} Nearest neighbor matching without replacement (1:1).
Settings and versions appear in Appendix~\ref{{app:pylibs}}. Identical means a maximum
absolute weight difference below $10^{{-8}}$. The maximum absolute standardized
difference uses treated sample standard deviations for all covariates, including
factor indicators. The last process supplies each result. Repeated successful
processes gave the same weights within each cell.}}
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
 & & & & & \multicolumn{{2}}{{c}}{{HC1, normal}} & \multicolumn{{3}}{{c}}{{CR2, $t$}} \\
\cmidrule(lr){{6-7}} \cmidrule(lr){{8-10}}
Design & $n$ & $G$ & ESS & True SD & RMS SE & \% & RMS SE & df & \% \\
\midrule
{body}
\bottomrule
\end{{tabular}}
\caption{{\label{{tab:coverage}} Here $G$ counts subclasses and the percentage columns give coverage. Conditional coverage of nominal 95\% intervals with the matched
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
    (out / "table7_big.tex").write_text(table7_big(stored, N), encoding="utf-8", newline="\n")
    (out / "table8_regimes.tex").write_text(table8_regimes(stored, N), encoding="utf-8", newline="\n")
    (out / "table9_pylibs.tex").write_text(table9_pylibs(stored, N), encoding="utf-8", newline="\n")
    (out / "table5_coverage.tex").write_text(table5_coverage(stored, N), encoding="utf-8", newline="\n")
    (out / "numbers.tex").write_text(N.tex(), encoding="utf-8", newline="\n")
    direct = ROOT / "benchmark" / "head_to_head"
    with tempfile.TemporaryDirectory() as work:
        subprocess.run([sys.executable, str(direct / "summarize.py"), str(direct / "recorded")],
                       cwd=work, check=True)
        generated = pathlib.Path(work) / "table10_direct.tex"
        (out / generated.name).write_text(generated.read_text(encoding="utf8"), encoding="utf8", newline="\n")
    print(N.tex())


if __name__ == "__main__":
    main()
