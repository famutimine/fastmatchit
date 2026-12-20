"""All match-stream configurations on one large Parquet file, each in a fresh process:
    python run_big_matchstream.py <data.parquet> <out_dir> [--timeout SECONDS] [--workdir DIR]
Writes results.csv (one row per configuration, with the status of failed runs) and the error
output of every run."""
import csv
import json
import pathlib
import subprocess
import sys
import time

HERE = pathlib.Path(__file__).parent
KEYS = ["nearest", "nearest_caliper", "nearest_ratio2", "nearest_replace", "nearest_exact",
        "nearest_mahvars3", "cem"]


def main():
    data, out = sys.argv[1], pathlib.Path(sys.argv[2])
    timeout = int(sys.argv[sys.argv.index("--timeout") + 1]) if "--timeout" in sys.argv else 3600
    wd = ["--workdir", sys.argv[sys.argv.index("--workdir") + 1]] if "--workdir" in sys.argv else []
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for k in KEYS:
        f = out / f"{k}.json"
        t0 = time.time()
        try:
            r = subprocess.run([sys.executable, str(HERE / "bench_big_matchstream.py"), k, data, str(f), *wd],
                               capture_output=True, text=True, timeout=timeout)
            (out / f"{k}.stderr.txt").write_text(r.stderr or "")
            if r.returncode == 0 and f.exists():
                rec = json.loads(f.read_text())
            else:
                err = (r.stderr or "").strip().splitlines()
                msg = err[-1] if err else f"exit {r.returncode}"
                st = "out of memory" if "memory" in msg.lower() or r.returncode in (3221225477, -9) else "failed"
                rec = dict(method=k, status=f"{st}: {msg}"[:200])
        except subprocess.TimeoutExpired:
            rec = dict(method=k, status=f"timeout ({timeout} s)")
        rec["process_wall_seconds"] = round(time.time() - t0, 1)
        rows.append(rec)
        print(json.dumps(rec), flush=True)
        cols = sorted({c for r_ in rows for c in r_})
        with open(out / "results.csv", "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
            wr.writeheader()
            wr.writerows(rows)


if __name__ == "__main__":
    main()
