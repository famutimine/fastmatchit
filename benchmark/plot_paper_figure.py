"""Draw Figure 3 of the paper (time by number of units) from the stored results.

Usage (from the repository root):  python benchmark/plot_paper_figure.py [results folder]
Reads benchmark/results_paper/ by default (main_1thread/ and r_rerun/) and writes
figure3_speed.pdf and .png there. Solid lines: first call in a fresh process; dotted lines:
steady-state calls in the same process (R above 100,000 units: first calls only).
"""
import pathlib
import sys

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).parent
C_PY, C_R = "#D55E00", "#0072B2"          # Okabe-Ito vermillion and blue
LABELS = {
    "nearest": "Nearest neighbor", "nearest_caliper": "Nearest, caliper 0.1",
    "nearest_ratio2": "Nearest, 2:1", "nearest_replace": "Nearest, with replacement",
    "nearest_exact": "Nearest within factor", "nearest_mahal": "Nearest, Mahalanobis",
    "nearest_mahal_exact_blk": "Mahalanobis, 200 blocks",
    "optimal": "Optimal pair", "optimal_exact_blk": "Optimal pair, 200 blocks",
    "full": "Full", "full_exact_blk": "Full, 200 blocks", "full_caliper": "Full, caliper 0.05",
    "quick": "Generalized full (quick)", "subclass": "Subclassification",
    "cem": "Coarsened exact", "summary": "summary()",
}
ORDER = ["nearest", "nearest_caliper", "nearest_ratio2", "nearest_replace", "nearest_exact",
         "nearest_mahal", "nearest_mahal_exact_blk", "optimal", "optimal_exact_blk", "full",
         "full_exact_blk", "full_caliper", "quick", "subclass", "cem", "summary"]


def _short(n):
    return f"{n / 1e6:g}M" if n >= 1e6 else f"{n / 1e3:g}k"


def draw(base, out_pdf, ncol=4, width=6.3, row_height=1.45):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    base = pathlib.Path(base)
    df = pd.read_csv(base / "main_1thread" / "results.csv")
    rr_file = base / "r_rerun" / "r_rerun.csv"
    rerun = pd.read_csv(rr_file) if rr_file.exists() else None
    meths = [m for m in ORDER if m in set(df.method)]
    nrow = int(np.ceil(len(meths) / ncol))
    rc = {"font.size": 6.5, "axes.titlesize": 6.5, "axes.spines.top": False,
          "axes.spines.right": False, "axes.grid": True, "grid.alpha": 0.25,
          "grid.linewidth": 0.4, "xtick.labelsize": 6, "ytick.labelsize": 6}
    with plt.rc_context(rc):
        fig, axes = plt.subplots(nrow, ncol, figsize=(width, row_height * nrow + 0.45),
                                 sharex=True, sharey=True, squeeze=False)
        for ax, k in zip(axes.flat, meths):
            s = df[df.method == k].sort_values("n")
            for lib, col, mk in (("py", C_PY, "o"), ("r", C_R, "s")):
                ok = s[s[f"{lib}_status"] == "ok"]
                ax.plot(ok.n, ok[f"{lib}_first_seconds"], color=col, marker=mk, ms=2.6, lw=1.1)
                st = ok.dropna(subset=[f"{lib}_steady_seconds"])
                ax.plot(st.n, st[f"{lib}_steady_seconds"], color=col, marker=mk, ms=2.4,
                        mfc="white", lw=0.9, ls=":")
            notes = []
            r_ok = s[s.r_status == "ok"]
            if rerun is not None and k in set(rerun.method):
                rrk = rerun[rerun.method == k].sort_values("n")
                ok = rrk[rrk.r_status == "ok"]
                if len(ok) and len(r_ok):
                    xs = list(r_ok.n.tail(1)) + list(ok.n)
                    ys = list(r_ok.r_first_seconds.tail(1)) + list(ok.r_seconds)
                    ax.plot(xs, ys, color=C_R, ls="--", lw=1.0)
                    ax.plot(ok.n, ok.r_seconds, color=C_R, marker="s", ms=3, mfc="white", lw=0)
                for _, row in rrk[rrk.r_status != "ok"].iterrows():
                    notes.append(f"R not done in {row['limit_seconds'] / 3600:g} h at {_short(row.n)}")
            fail = s[(s.r_status != "ok") & ~s.r_status.astype(str).str.startswith(("not run", "skipped"))]
            if rerun is not None:
                fail = fail[~fail.n.isin(rerun[rerun.method == k].n)]
            for _, row in fail.iterrows():
                st = str(row.r_status)
                why = ("out of memory" if "memory" in st else
                       "not done in 30 min" if "timeout" in st else "failed")
                notes.append(f"R {why} at {_short(row.n)}")
            if notes:
                ax.text(0.03, 0.97, "\n".join(notes), transform=ax.transAxes, va="top",
                        ha="left", fontsize=5.5, color=C_R)
            ax.set_title(LABELS.get(k, k), loc="left")
            ax.set_xscale("log")
            ax.set_yscale("log")
        for ax in axes.flat[len(meths):]:
            ax.set_visible(False)
        for ax in axes[-1]:
            ax.set_xlabel("Units")
        for ax in axes[:, 0]:
            ax.set_ylabel("Seconds")
        handles = [Line2D([], [], color=C_PY, marker="o", ms=3, lw=1.1, label="fastmatchit, first call"),
                   Line2D([], [], color=C_PY, marker="o", ms=3, mfc="white", ls=":", lw=0.9,
                          label="fastmatchit, steady state"),
                   Line2D([], [], color=C_R, marker="s", ms=3, lw=1.1, label="MatchIt, first call"),
                   Line2D([], [], color=C_R, marker="s", ms=3, mfc="white", ls=":", lw=0.9,
                          label="MatchIt, steady state")]
        if rerun is not None:
            handles.append(Line2D([], [], color=C_R, marker="s", ms=3, mfc="white", ls="--",
                                  lw=1.0, label="MatchIt, single run, 3-hour limit"))
        fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=3,
                   frameon=False, fontsize=6.5)
        fig.tight_layout(rect=(0, 0, 1, 1 - 0.5 / fig.get_size_inches()[1]))
        out_pdf = pathlib.Path(out_pdf)
        # the observations actually drawn, read back from the figure, for an automatic check
        # of the plotted data (written beside the PDF as figure3_points.csv)
        pts = []
        for ax in axes.flat:
            if not ax.get_visible():
                continue
            for i, ln in enumerate(ax.get_lines()):
                for x, y in ln.get_xydata():
                    pts.append(dict(panel=ax.get_title(loc="left"), line=i,
                                    color=matplotlib.colors.to_hex(ln.get_color()),
                                    style=ln.get_linestyle(), marker=str(ln.get_marker()),
                                    units=int(x), seconds=float(y)))
            for t in ax.texts:
                pts.append(dict(panel=ax.get_title(loc="left"), line=-1, color="", style="note",
                                marker="", units=0, seconds=float("nan"),
                                note=t.get_text().replace("\n", "; ")))
        pd.DataFrame(pts).to_csv(out_pdf.with_name("figure3_points.csv"), index=False,
                                 lineterminator="\n", float_format="%.10g")
        fig.savefig(out_pdf)
        fig.savefig(out_pdf.with_suffix(".png"), dpi=200)
        plt.close(fig)


if __name__ == "__main__":
    base = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "results_paper"
    draw(base, base / "figure3_speed.pdf")
    print("Wrote", base / "figure3_speed.pdf")
