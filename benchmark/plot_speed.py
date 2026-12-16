"""Speed chart: one small panel per method, fastmatchit and R MatchIt on the same log axes.

Usage (from the benchmark folder):  python plot_speed.py
Reads results/results.csv (and results/r_rerun.csv when present) and writes results/speed.png
and results/speed.pdf.
"""
import pathlib

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).parent
RES = HERE / "results"
C_PY, C_R = "#D55E00", "#0072B2"          # Okabe-Ito vermillion and blue
LABELS = {
    "nearest": "Nearest neighbor", "nearest_caliper": "Nearest, caliper 0.1",
    "nearest_ratio2": "Nearest, 2:1", "nearest_replace": "Nearest, with replacement",
    "nearest_exact": "Nearest, exact on factor", "nearest_mahal": "Nearest, Mahalanobis",
    "optimal": "Optimal pair", "full": "Full", "quick": "Quick (generalized full)",
    "subclass": "Subclassification", "cem": "Coarsened exact", "summary": "summary()",
}


def _short(n):
    return f"{n / 1e6:g}M" if n >= 1e6 else f"{n / 1e3:g}k"


def plot_speed(df, rerun=None, path_png=RES / "speed.png", path_pdf=RES / "speed.pdf",
               ncol=4, width=10.0, row_height=2.25, extra=None, labels=("fastmatchit", None)):
    """extra: optional second fastmatchit result (same columns), drawn dotted, for example
    the run with all threads when df holds the one-thread run; labels names the two."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    df = df.copy()
    for col in ("r_status", "r_seconds", "py_status", "py_seconds"):
        if col not in df:
            df[col] = np.nan
    df["r_status"] = df["r_status"].fillna("skipped")
    meths = list(dict.fromkeys(df["method"]))
    nrow = int(np.ceil(len(meths) / ncol))
    rc = {"font.size": 8, "axes.titlesize": 9, "axes.spines.top": False,
          "axes.spines.right": False, "axes.grid": True, "grid.alpha": 0.25,
          "grid.linewidth": 0.5}
    with plt.rc_context(rc):
        fig, axes = plt.subplots(nrow, ncol, figsize=(width, row_height * nrow + 0.6), sharex=True,
                                 sharey=True, squeeze=False)
        for ax, k in zip(axes.flat, meths):
            s = df[df.method == k].sort_values("n")
            py = s[s.py_status == "ok"]
            ax.plot(py.n, py.py_seconds, color=C_PY, marker="o", ms=3.5, lw=1.4)
            if extra is not None:
                e = extra[(extra.method == k) & (extra.py_status == "ok")].sort_values("n")
                ax.plot(e.n, e.py_seconds, color=C_PY, marker="o", ms=3, mfc="white", lw=1.1, ls=":")
            r = s[s.r_status == "ok"]
            ax.plot(r.n, r.r_seconds, color=C_R, marker="s", ms=3.5, lw=1.4)
            notes = []
            if rerun is not None:
                rr = rerun[rerun.method == k].sort_values("n")
                ok = rr[rr.r_status == "ok"]
                if len(ok):
                    # connect the last regular R point to the rerun points, dashed
                    xs = list(r.n.tail(1)) + list(ok.n)
                    ys = list(r.r_seconds.tail(1)) + list(ok.r_seconds)
                    ax.plot(xs, ys, color=C_R, ls="--", lw=1.2)
                    ax.plot(ok.n, ok.r_seconds, color=C_R, marker="s", ms=4, mfc="white", lw=0)
                for _, row in rr[rr.r_status != "ok"].iterrows():
                    lim = row.get("limit_seconds")
                    hours = f"{lim / 3600:g} h" if pd.notna(lim) else "the limit"
                    notes.append(f"R over {hours} at {_short(row.n)}")
            fail = s[(s.r_status != "ok") & ~s.r_status.astype(str).str.startswith("not run")]
            if rerun is not None:
                fail = fail[~fail.n.isin(rerun[rerun.method == k].n)]
            for _, row in fail.iterrows():
                why = "out of memory" if "memory" in str(row.r_status) else "over 15 min"
                notes.append(f"R {why} at {_short(row.n)}")
            if notes:
                ax.text(0.03, 0.97, "\n".join(notes), transform=ax.transAxes, va="top",
                        ha="left", fontsize=7, color=C_R)
            ax.set_title(LABELS.get(k, k), loc="left")
            ax.set_xscale("log")
            ax.set_yscale("log")
        for ax in axes.flat[len(meths):]:
            ax.set_visible(False)
        for ax in axes[-1]:
            ax.set_xlabel("Number of units")
        for ax in axes[:, 0]:
            ax.set_ylabel("Seconds")
        handles = [Line2D([], [], color=C_PY, marker="o", ms=4, lw=1.4, label=labels[0])]
        if extra is not None:
            handles.append(Line2D([], [], color=C_PY, marker="o", ms=4, mfc="white", ls=":", lw=1.1,
                                  label=labels[1]))
        handles += [
                   Line2D([], [], color=C_R, marker="s", ms=4, lw=1.4, label="R MatchIt")]
        if rerun is not None and (rerun.r_status == "ok").any():
            handles.append(Line2D([], [], color=C_R, marker="s", ms=4, mfc="white", ls="--",
                                  lw=1.2, label="R MatchIt, rerun with a 3-hour limit"))
        height = fig.get_size_inches()[1]
        lrows = int(np.ceil(len(handles) / (2 if width < 8 else 4)))
        fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.0),
                   ncol=2 if width < 8 else 4, frameon=False, fontsize=8.5)
        fig.tight_layout(rect=(0, 0, 1, 1 - (0.2 + 0.18 * lrows) / height))
        fig.savefig(path_png, dpi=200)
        fig.savefig(path_pdf)
        plt.close(fig)


if __name__ == "__main__":
    df = pd.read_csv(RES / "results.csv")
    rr = pd.read_csv(RES / "r_rerun.csv") if (RES / "r_rerun.csv").exists() else None
    plot_speed(df, rr)
    print("Wrote", RES / "speed.png", "and", RES / "speed.pdf")
