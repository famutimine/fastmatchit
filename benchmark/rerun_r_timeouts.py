"""Rerun only the R MatchIt cells that hit the time limit in run_benchmark.py.

Usage (from the benchmark folder, after run_benchmark.py has finished):
    python rerun_r_timeouts.py                  # 3-hour limit per run
    python rerun_r_timeouts.py --timeout 0      # no limit
    python rerun_r_timeouts.py --include-skipped  # also sizes skipped after a timeout

Each cell runs once (a single run, not the median of three). Results go to
results/r_rerun.csv and results/r_rerun.md, with the agreement check against the
fastmatchit result of the same cell.
"""
import argparse
import json
import pathlib
import sys
import time

import pandas as pd

HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE))
import run_benchmark as rb  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--timeout", type=int, default=3 * 3600, help="seconds per run; 0 = no limit")
    ap.add_argument("--rscript", default=None)
    ap.add_argument("--include-skipped", action="store_true",
                    help="also run larger sizes that were skipped after a timeout")
    a = ap.parse_args()
    res = pd.read_csv(rb.RES / "results.csv")
    st = res["r_status"].fillna("").astype(str)
    timed_out = res[st.str.startswith("timeout")]
    cells = list(zip(timed_out["n"], timed_out["method"]))
    if a.include_skipped:
        to_methods = set(timed_out["method"])
        sk = res[st.str.startswith("not run") & res["method"].isin(to_methods)]
        cells += list(zip(sk["n"], sk["method"]))
    if not cells:
        print("No R cells hit the time limit; nothing to rerun.")
        return
    # cells already rerun (any outcome) are not run again
    prev = rb.RES / "r_rerun.csv"
    rows = pd.read_csv(prev).to_dict("records") if prev.exists() else []
    done = {(int(r["n"]), r["method"]) for r in rows}
    cells = [(n, k) for n, k in cells if (int(n), k) not in done]
    if not cells:
        print("All R cells that hit the time limit have already been rerun (see results/r_rerun.md).")
        return
    rscript = rb.find_rscript(a.rscript)
    if not rscript:
        print("Rscript not found: pass --rscript")
        sys.exit(1)
    limit = None if a.timeout <= 0 else a.timeout
    print(f"Rerunning {len(cells)} R cell(s), one run each, limit "
          f"{'none' if limit is None else f'{limit} s'}:", flush=True)
    for n, key in cells:
        csv = rb.DATA / f"sim_{n}.csv"
        out = rb.RAW / f"r_{key}_{n}_rerun.json"
        cmd = [rscript, str(HERE / "bench_r.R"), str(csv), key, str(out)]
        started = time.strftime("%Y-%m-%d %H:%M")
        status, wall, msg, err, ran = rb.run(cmd, limit if limit is not None else 10 ** 9)
        rec = dict(n=n, method=key, started=started, limit_seconds=limit,
                   r_status=status if status == "ok" else f"{status} {msg}".strip(),
                   r_seconds=None, process_wall_seconds=round(wall, 1), agreement="")
        if status == "ok":
            r = json.loads(out.read_text())
            rec["r_seconds"] = r["seconds"]
            pyf = rb.RAW / f"py_{key}_{n}.json"
            if pyf.exists():
                py = json.loads(pyf.read_text())
                treat = pd.read_csv(csv, usecols=["treat"])["treat"].values
                rec["py_seconds"] = py["seconds"]
                rec["speedup"] = r["seconds"] / max(py["seconds"], 1e-9)
                rec["agreement"] = rb.compare(key, py, r, treat)
        rows.append(rec)
        print(f"n={n:>8} {key:16s} R={rec['r_seconds']}  {rec['r_status'][:40]}  {rec['agreement']}",
              flush=True)
        pd.DataFrame(rows).to_csv(rb.RES / "r_rerun.csv", index=False, lineterminator="\n")

    df = pd.DataFrame(rows)
    lines = ["# R MatchIt cells rerun without the 15-minute limit", "",
             f"Each cell ran once; limit per run: {'none' if limit is None else f'{limit:,} s'}.", "",
             "| n | Method | R seconds | fastmatchit seconds | Speedup | Status | Agreement |",
             "|---|---|---|---|---|---|---|"]
    for r in df.to_dict("records"):
        f = lambda v, d=2: "" if v is None or pd.isna(v) else f"{v:,.{d}f}"
        lines.append(f"| {r['n']:,} | {r['method']} | {f(r.get('r_seconds'))} | {f(r.get('py_seconds'), 3)} | "
                     f"{f(r.get('speedup'), 0)} | {r['r_status']} | {r.get('agreement', '')} |")
    (rb.RES / "r_rerun.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
