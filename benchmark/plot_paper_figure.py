"""Reconstruct the paired one-thread first-call comparison from process records."""
import math
import pathlib
import statistics
import sys

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).parent
C_PY, C_R = "#D55E00", "#0072B2"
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


def verified(base):
    grid = pathlib.Path(base) / "paired"
    df = pd.read_csv(grid / "results.csv")
    obs = pd.read_csv(grid / "attempts.csv")
    sizes = (1000, 10000, 100000, 500000, 1000000)
    wanted = {(m, n) for m in ORDER for n in sizes}
    if set(zip(df.method, df.n)) != wanted or len(df) != len(wanted):
        raise ValueError("Incomplete comparison grid")
    seen = 0
    for row in df.itertuples():
        cell = obs[(obs.n == row.n) & (obs.method == row.method)]
        for side in ("py", "r"):
            a = cell[cell.side == side].sort_values("block")
            seen += len(a)
            key = (row.method, row.n, side)
            status = getattr(row, side + "_status")
            t = getattr(row, side + "_seconds")
            if not 1 <= len(a) <= 3 or a.block.tolist() != list(range(1, len(a)+1)):
                raise ValueError(key)
            if a.status.tolist() != ["ok"] * (len(a)-1) + [status]:
                raise ValueError(key)
            if status == "ok":
                if (len(a) != 3 or not (a.exit_code == 0).all() or not (a.seconds >= 0).all()
                        or not np.isfinite(a.seconds).all() or not math.isclose(
                            statistics.median(a.seconds), t, rel_tol=1e-10)):
                    raise ValueError(key)
            elif status not in ("timeout", "R heap limit", "memory guard", "allocation failure") or pd.notna(t):
                raise ValueError(key)
        for _, group in cell.groupby("block"):
            if len(group) == 2 and set(group.order) != {0, 1}:
                raise ValueError("Order mismatch")
    if seen != len(obs):
        raise ValueError("Unrecognized observations")
    return df


def draw(base, out_pdf, ncol=4, width=6.3, row_height=1.5):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    df = verified(base)
    rc = {"font.size": 7, "axes.titlesize": 6.5, "axes.spines.top": False,
          "axes.spines.right": False, "axes.grid": True, "grid.alpha": .25,
          "grid.linewidth": .4, "xtick.labelsize": 6, "ytick.labelsize": 6}
    styles = [("py", C_PY, "o", "-", "fastmatchit (Python)"),
              ("r", C_R, "s", "--", "MatchIt (R)")]
    pts = []
    with plt.rc_context(rc):
        fig, axes = plt.subplots(4, ncol, figsize=(width, row_height * 4 + .42),
                                 sharex=True, sharey=True, squeeze=False)
        for ax, key in zip(axes.flat, ORDER):
            cell = df[df.method == key].sort_values("n")
            ax.set_title(LABELS[key], loc="left", pad=4)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(640, 1650000)
            ax.set_ylim(.003, 1700)
            ax.set_xticks([1e3, 1e4, 1e5, 1e6], ["1k", "10k", "100k", "1M"])
            ax.set_yticks([.01, .1, 1, 10, 100, 1000], ["0.01", "0.1", "1", "10", "100", "1000"])
            ax.minorticks_off()
            ax.tick_params(length=2)
            for side, color, marker, style, label in styles:
                values = cell[side+"_seconds"].where(cell[side+"_seconds"] > 0)
                ax.plot(cell.n, values, color=color, marker=marker, ms=3, lw=1.05,
                        ls=style, mfc=color if side == "py" else "white", mew=.85)
                for n, val, status in zip(cell.n, values, cell[side+"_status"]):
                    mark = ""
                    if pd.isna(val):
                        mark = "T" if status == "timeout" else ("Z" if status == "ok" else "M")
                        ax.text(n, .05, mark, transform=ax.get_xaxis_transform(), ha="center",
                                va="bottom", color=color, fontsize=6, weight="bold")
                    elif val < .003 or val > 1700:
                        raise ValueError("Point outside figure bounds")
                    pts.append(dict(panel=LABELS[key], method=key, package=side, units=n,
                                    seconds=val, status=status, symbol=mark))
        for ax in axes[-1]:
            ax.set_xlabel("Units", labelpad=2)
        for ax in axes[:, 0]:
            ax.set_ylabel("Seconds", labelpad=2)
        handles = [Line2D([], [], color=c, marker=m, ls=ls, ms=3, lw=1.1,
                          mfc=c if side=="py" else "white", label=label)
                   for side, c, m, ls, label in styles]
        fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False, fontsize=8)
        fig.subplots_adjust(left=.105, right=.984, bottom=.077, top=.905, wspace=.23, hspace=.46)
        out_pdf = pathlib.Path(out_pdf)
        pd.DataFrame(pts).to_csv(out_pdf.with_name("figure3_points.csv"), index=False,
                                  lineterminator="\n", float_format="%.10g")
        fig.savefig(out_pdf, metadata={"CreationDate": None})
        fig.savefig(out_pdf.with_suffix(".png"), dpi=180)
        plt.close(fig)


if __name__ == "__main__":
    base = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "results_paper"
    draw(base, base / "figure3_speed.pdf")

