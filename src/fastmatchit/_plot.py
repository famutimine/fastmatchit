"""Balance diagnostic plots (equivalents of plot.matchit() and plot.summary.matchit()).

All functions return matplotlib Figure objects (or a list of Figures when the covariates are
split across pages), styled for publication: colorblind-safe Okabe-Ito colors, light grids,
no top/right spines. Save with ``fig.savefig("file.png", dpi=300)`` or ``.pdf``.
"""
from __future__ import annotations

from contextlib import contextmanager

import numpy as np
import pandas as pd

from . import _design as D

# Okabe & Ito (2008) colorblind-safe palette
C_T = "#D55E00"   # treated: vermillion
C_C = "#0072B2"   # control: blue
C_ALL = "#999999"
C_GRID = "#E5E5E5"
THEME = {
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "xtick.labelsize": 8,
    "ytick.labelsize": 8, "legend.fontsize": 8, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": C_GRID, "grid.linewidth": 0.6,
    "axes.axisbelow": True, "figure.dpi": 110, "savefig.dpi": 300, "savefig.bbox": "tight",
    "font.family": "sans-serif",
}


@contextmanager
def _style():
    import matplotlib.pyplot as plt
    with plt.rc_context(THEME):
        yield plt


def _xs(m, which_xs=None, data=None):
    if which_xs is None:
        return m.X
    data = m.data if data is None else data
    if isinstance(which_xs, str):
        return D.model_frame(which_xs.strip().lstrip("~"), data)
    return data[list(which_xs)]


def _wquant(x, w, probs):
    o = np.argsort(x, kind="stable")
    x, w = x[o], w[o]
    cw = np.cumsum(w)
    cw = cw / cw[-1]
    return np.interp(probs, cw, x)


def _wecdf(x, w):
    o = np.argsort(x, kind="stable")
    return x[o], np.cumsum(w[o]) / w.sum()


def _is_binary(x):
    return bool(np.all((x == 0) | (x == 1)))


def _kde(x, w, grid, bw=None):
    from scipy.stats import gaussian_kde
    if len(x) < 2 or np.ptp(x) == 0:
        return np.zeros_like(grid)
    return gaussian_kde(x, weights=w, bw_method=bw)(grid)


def _groups(m):
    t = m.treat.values
    w = m.weights.values
    sw = np.ones(len(t)) if m.s_weights is None else m.s_weights.values
    return t, w, sw


def plot_matchit(m, type="qq", which_xs=None, data=None, subclass=None, per_page=6,
                 figsize=None, title=None, **kw):
    """Balance plots. type: 'qq', 'ecdf', 'density', 'jitter', 'histogram', 'overlap'."""
    type = type.lower()
    if type in ("jitter", "histogram", "hist", "overlap", "ps"):
        if m.distance is None:
            raise ValueError(f"type = '{type}' requires a propensity score distance")
        f = {"jitter": _jitter, "histogram": _histogram, "hist": _histogram,
             "overlap": _overlap, "ps": _overlap}[type]
        return f(m, figsize=figsize, title=title, **kw)
    if type not in ("qq", "ecdf", "density"):
        raise ValueError("type must be one of 'qq', 'ecdf', 'density', 'jitter', 'histogram', 'overlap'")
    X = D.covs_matrix(_xs(m, which_xs, data))
    if m.distance is not None and which_xs is None:
        X.insert(0, "distance", m.distance.values)
    cols = list(X.columns)
    pages = [cols[i:i + per_page] for i in range(0, len(cols), per_page)] or [[]]
    figs = [_var_page(m, X, pg, type, figsize, title) for pg in pages]
    return figs[0] if len(figs) == 1 else figs


def _var_page(m, X, cols, type, figsize, title):
    t, w, sw = _groups(m)
    with _style() as plt:
        fig, axes = plt.subplots(len(cols), 2, figsize=figsize or (7.0, 1.9 * len(cols) + 0.6),
                                 squeeze=False)
        for r, c in enumerate(cols):
            x = X[c].values.astype(float)
            binv = _is_binary(x)
            for k, (lab, ww) in enumerate([("All", sw), ("Matched", w * sw)]):
                ax = axes[r, k]
                i1 = (t == 1) & (ww > 0)
                i0 = (t == 0) & (ww > 0)
                if binv:
                    p1 = np.average(x[i1], weights=ww[i1])
                    p0 = np.average(x[i0], weights=ww[i0])
                    ax.barh([1, 0], [p1, p0], color=[C_T, C_C], height=0.55)
                    ax.set_yticks([1, 0])
                    ax.set_yticklabels(["Treated", "Control"])
                    ax.set_xlim(0, 1)
                    for yy, p in ((1, p1), (0, p0)):
                        ax.text(min(p + 0.02, 0.88), yy, f"{p:.2f}", va="center", fontsize=7)
                    ax.grid(axis="y", visible=False)
                elif type == "qq":
                    probs = np.linspace(0.01, 0.99, 99)
                    q1 = _wquant(x[i1], ww[i1], probs)
                    q0 = _wquant(x[i0], ww[i0], probs)
                    lo, hi = np.nanmin(x), np.nanmax(x)
                    ax.plot([lo, hi], [lo, hi], color=C_ALL, lw=0.8, zorder=1)
                    ax.scatter(q0, q1, s=7, color="#222222", zorder=2)
                    ax.set_xlabel("Control quantiles", fontsize=8)
                    if k == 0:
                        ax.set_ylabel("Treated quantiles", fontsize=8)
                elif type == "ecdf":
                    for msk, col_, g in ((i1, C_T, "Treated"), (i0, C_C, "Control")):
                        xs_, cw = _wecdf(x[msk], ww[msk])
                        ax.step(xs_, cw, where="post", color=col_, lw=1.3, label=g)
                    ax.set_ylim(0, 1.02)
                else:  # density
                    grid = np.linspace(np.min(x), np.max(x), 256)
                    for msk, col_, g in ((i1, C_T, "Treated"), (i0, C_C, "Control")):
                        dens = _kde(x[msk], ww[msk], grid)
                        ax.fill_between(grid, dens, color=col_, alpha=0.25, lw=0)
                        ax.plot(grid, dens, color=col_, lw=1.2, label=g)
                    ax.set_ylim(bottom=0)
                if k == 0:
                    ax.annotate(c, xy=(-0.32 if binv else (-0.36 if type == "qq" else -0.25), 0.5),
                                xycoords="axes fraction",
                                rotation=90, va="center", ha="center", fontsize=9, fontweight="bold")
                if r == 0:
                    ax.set_title(lab)
        # space above the panels, in inches, for the title and the legend
        height = fig.get_size_inches()[1]
        top_in = 0.0
        if title:
            top_in += 0.35
            fig.text(0.5, 1 - 0.05 / height, title, ha="center", va="top", fontsize=11)
        if type in ("ecdf", "density"):
            h, l = axes[0, 1].get_legend_handles_labels()
            if not h:
                h, l = _legend_handles()
            fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, 1 - top_in / height),
                       frameon=False, ncol=2)
            top_in += 0.3
        fig.tight_layout(rect=(0.03, 0, 1, 1 - top_in / height))
        return fig


def _legend_handles():
    from matplotlib.patches import Patch
    return [Patch(color=C_T), Patch(color=C_C)], ["Treated", "Control"]


def _jitter(m, figsize=None, title=None, seed=0, **kw):
    t, w, sw = _groups(m)
    d = m.distance.values
    rng = np.random.default_rng(seed)
    groups = [("Unmatched treated", (t == 1) & (w == 0), C_T, False),
              ("Matched treated", (t == 1) & (w > 0), C_T, True),
              ("Matched control", (t == 0) & (w > 0), C_C, True),
              ("Unmatched control", (t == 0) & (w == 0), C_C, False)]
    with _style() as plt:
        fig, ax = plt.subplots(figsize=figsize or (7.0, 3.6))
        mw = w[w > 0].mean() if (w > 0).any() else 1.0
        for k, (lab, msk, col, matched) in enumerate(groups):
            y = 4 - k + rng.uniform(-0.3, 0.3, msk.sum())
            size = 6 + 30 * w[msk] / mw if matched else 6
            ax.scatter(d[msk], y, s=size, facecolors="none", edgecolors=col, lw=0.6,
                       alpha=0.8 if msk.sum() < 5000 else 0.3)
        ax.set_yticks([4, 3, 2, 1])
        ax.set_yticklabels([g[0] for g in groups])
        ax.set_xlabel("Propensity score")
        ax.grid(axis="y", visible=False)
        ax.set_title(title or "Distribution of propensity scores")
        if (w > 0).any() and np.ptp(w[w > 0]) > 1e-9:
            ax.annotate("Point size is proportional to the matching weight", xy=(1, 0),
                        xycoords="axes fraction", xytext=(0, -30), textcoords="offset points",
                        ha="right", va="top", fontsize=7, color="#555555")
        fig.tight_layout()
        return fig


def _histogram(m, figsize=None, title=None, bins=30, **kw):
    t, w, sw = _groups(m)
    d = m.distance.values
    edges = np.histogram_bin_edges(d, bins=bins)
    with _style() as plt:
        fig, axes = plt.subplots(2, 2, figsize=figsize or (7.0, 4.8), sharex=True)
        for col, (lab, ww) in enumerate([("All", sw), ("Matched", w * sw)]):
            for row, (grp, g, c) in enumerate([("treated", 1, C_T), ("control", 0, C_C)]):
                ax = axes[row, col]
                msk = (t == g) & (ww > 0)
                ax.hist(d[msk], bins=edges, weights=ww[msk], density=True, color=c, alpha=0.85,
                        edgecolor="white", linewidth=0.4)
                ax.set_title(f"{lab}: {grp}")
        for ax in axes[1]:
            ax.set_xlabel("Propensity score")
        for ax in axes[:, 0]:
            ax.set_ylabel("Density")
        if title:
            fig.suptitle(title)
        fig.tight_layout()
        return fig


def _overlap(m, figsize=None, title=None, bins=40, **kw):
    """Mirrored propensity score distributions (treated up, control down), before and after."""
    t, w, sw = _groups(m)
    d = m.distance.values
    edges = np.histogram_bin_edges(d, bins=bins)
    with _style() as plt:
        fig, axes = plt.subplots(1, 2, figsize=figsize or (8.0, 3.6), sharey=True)
        for ax, (lab, ww) in zip(axes, [("Before matching", sw), ("After matching", w * sw)]):
            h1, _ = np.histogram(d[(t == 1) & (ww > 0)], bins=edges, weights=ww[(t == 1) & (ww > 0)], density=True)
            h0, _ = np.histogram(d[(t == 0) & (ww > 0)], bins=edges, weights=ww[(t == 0) & (ww > 0)], density=True)
            ctr = (edges[:-1] + edges[1:]) / 2
            wd = np.diff(edges)
            ax.bar(ctr, h1, width=wd, color=C_T, alpha=0.85, label="Treated", edgecolor="white", lw=0.3)
            ax.bar(ctr, -h0, width=wd, color=C_C, alpha=0.85, label="Control", edgecolor="white", lw=0.3)
            ax.axhline(0, color="#333333", lw=0.8)
            ax.set_title(lab)
            ax.set_xlabel("Propensity score")
        lim = max(abs(a) for ax in axes for a in ax.get_ylim())
        axes[0].set_ylim(-lim, lim)
        axes[0].set_ylabel("Density")
        axes[0].yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{abs(v):g}"))
        h, l = axes[1].get_legend_handles_labels()
        height = fig.get_size_inches()[1]
        top_in = 0.3
        if title:
            fig.text(0.5, 1 - 0.05 / height, title, ha="center", va="top", fontsize=11)
            top_in += 0.35
        fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, 1 - (top_in - 0.3) / height),
                   frameon=False, ncol=2)
        fig.tight_layout(rect=(0, 0, 1, 1 - top_in / height))
        return fig


STAT_COLS = {"smd": ("Std. Mean Diff.", "Mean Diff."), "var_ratio": ("Var. Ratio",),
             "ecdf_mean": ("eCDF Mean", "eQQ Mean"), "ecdf_max": ("eCDF Max", "eQQ Max")}


def love_plot(s, stat="smd", abs=True, var_order="data", threshold=None, drop_distance=False,
              figsize=None, title=None, **kw):
    """Love plot of a balance statistic for all and matched samples.

    stat: 'smd' (default), 'var_ratio', 'ecdf_mean' or 'ecdf_max'.
    var_order: 'data', 'matched', 'unmatched' or 'alphabetical'.
    threshold: values drawn as dashed lines (default 0.1, or 2 for variance ratios); the region
        inside the first threshold is shaded. False draws none.
    """
    cols = [c for c in STAT_COLS[stat] if c in s.sum_matched.columns]
    if not cols:
        raise ValueError(f"statistic '{stat}' is not in this summary")
    col = cols[0]
    b = s.sum_matched[col]
    a = s.sum_all[col] if s.sum_all is not None else None
    if drop_distance and "distance" in b.index:
        b = b.drop("distance")
        a = a.drop("distance") if a is not None else None
    is_ratio = stat == "var_ratio"
    if is_ratio:
        # variance ratios are not defined for binary variables; leave those rows out
        keep = b.notna() if a is None else (b.notna() | a.notna())
        b = b[keep]
        a = a[keep] if a is not None else None
    names = list(b.index)
    vb = b.values.astype(float)
    va = a.values.astype(float) if a is not None else None
    if abs and not is_ratio:
        vb = np.abs(vb)
        va = np.abs(va) if va is not None else None
    if var_order == "matched":
        o = np.argsort(np.nan_to_num(vb, nan=-1))
    elif var_order == "unmatched" and va is not None:
        o = np.argsort(np.nan_to_num(va, nan=-1))
    elif var_order == "alphabetical":
        o = np.argsort(names)[::-1]
    else:
        o = np.arange(len(names))[::-1]
    y = np.arange(len(names))
    with _style() as plt:
        fig, ax = plt.subplots(figsize=figsize or (6.0, 0.28 * len(names) + 1.4))
        if threshold is None:
            threshold = 2.0 if is_ratio else 0.1
        ths = [] if threshold is False else list(np.atleast_1d(threshold))
        if is_ratio:
            ths = ths or [2.0]
            for i, th in enumerate(ths):
                ax.axvline(th, color=C_ALL, ls="--", lw=0.8,
                           label=f"Threshold ({1 / th:g} to {th:g})" if i == 0 else None)
                ax.axvline(1 / th, color=C_ALL, ls="--", lw=0.8)
            ax.axvline(1, color="#333333", lw=0.8, label="Perfect balance (1)")
            ax.set_xscale("log")
        else:
            if ths:
                lo = 0 if abs else -ths[0]
                ax.axvspan(lo, ths[0], color="#F0F0F0", zorder=0)
            for i, th in enumerate(ths):
                ax.axvline(th, color=C_ALL, ls="--", lw=0.8,
                           label=(f"Threshold ({th:g})" if abs else f"Threshold (\u00b1{th:g})")
                           if i == 0 else None)
                if not abs:
                    ax.axvline(-th, color=C_ALL, ls="--", lw=0.8)
            ax.axvline(0, color="#333333", lw=0.8, label="Perfect balance (0)")
        if va is not None:
            for i in range(len(names)):
                ax.plot([va[o][i], vb[o][i]], [y[i], y[i]], color="#CCCCCC", lw=1, zorder=1)
            ax.scatter(va[o], y, facecolors="white", edgecolors=C_C, s=28, lw=1.2, label="All", zorder=3)
        ax.scatter(vb[o], y, color=C_T, s=28, label="Matched", zorder=4)
        ax.set_yticks(y)
        ax.set_yticklabels([names[i] for i in o])
        ax.grid(axis="y", visible=False)
        lab = {"smd": "standardized mean difference", "var_ratio": "Variance ratio",
               "ecdf_mean": "eCDF mean difference", "ecdf_max": "eCDF maximum difference"}[stat]
        if col.startswith("Mean Diff"):
            lab = "mean difference"
        if abs and not is_ratio:
            lab = "Absolute " + lab
        ax.set_xlabel(lab[0].upper() + lab[1:])
        if is_ratio:
            # plain tick labels (0.5, 1, 2) instead of powers of ten
            from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator
            lo, hi = ax.get_xlim()
            cand = [0.05, 0.1, 0.2, 0.25, 0.5, 1, 2, 4, 5, 10, 20]
            ticks = [v for v in cand if lo <= v <= hi]
            ax.xaxis.set_major_locator(FixedLocator(ticks))
            ax.set_xticklabels([f"{v:g}" for v in ticks])
            ax.xaxis.set_minor_locator(NullLocator())
            ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_ylim(-0.6, len(names) - 0.4)
        # legend above the plotting area, so it never covers points
        h, l = ax.get_legend_handles_labels()
        order = [l.index(k) for k in ("All", "Matched") if k in l] + \
            [i for i, k in enumerate(l) if k not in ("All", "Matched")]
        ax.legend([h[i] for i in order], [l[i] for i in order], frameon=False,
                  loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=len(order),
                  borderaxespad=0.2, handletextpad=0.4, columnspacing=1.4, handlelength=1.6)
        ax.set_title(title or "Covariate balance", pad=22)
        fig.tight_layout()
        return fig
