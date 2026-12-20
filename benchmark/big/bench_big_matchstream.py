"""One match-stream run on the large data, as bench_big_one.py does for fastmatchit:
    python bench_big_matchstream.py <method> <data.parquet> <out.json> [--workdir DIR]

The kernels are compiled on small data first (not timed), as for fastmatchit. The timed call
starts from the Parquet file, so, unlike the fastmatchit runs (data generated in memory), it
includes reading the data. Records the call time, the matched counts, the peak resident memory
of the process and the increase in resident memory during the call (sampled every 50 ms).
"""
import json
import pathlib
import sys
import threading
import time
import warnings

warnings.simplefilter("ignore")
import numpy as np  # noqa: E402
import polars as pl  # noqa: E402
import psutil  # noqa: E402
import match_stream as ms  # noqa: E402

X16 = [f"x{i + 1}" for i in range(16)]
SCORE = X16 + ["b1", "b2", "cat1_b", "cat1_c", "cat1_d", "cat2_v", "cat2_w"]
FML = "treat ~ " + " + ".join(SCORE)
METHODS = {
    "nearest": ("nn", FML, {}),
    "nearest_caliper": ("nn", FML, dict(caliper=0.1)),
    "nearest_ratio2": ("nn", FML, dict(n_matches=2)),
    "nearest_replace": ("nn", FML, dict(replace=True)),
    "nearest_exact": ("nn", FML, dict(exact="cat1")),
    "nearest_mahvars3": ("nn", FML, dict(mahalanobis_vars=["x1", "x2", "x3"])),
    "cem": ("cem", "treat ~ " + " + ".join(X16 + ["b1", "b2"]),
            dict(cutpoints=4, exact=["cat1", "cat2"])),
}


class Poll:
    def __enter__(self):
        self.p = psutil.Process()
        self.base = self.peak = self.p.memory_info().rss
        self.stop = False
        self.th = threading.Thread(target=self.run, daemon=True)
        self.th.start()
        return self

    def run(self):
        while not self.stop:
            self.peak = max(self.peak, self.p.memory_info().rss)
            time.sleep(0.05)

    def __exit__(self, *a):
        self.stop = True
        self.th.join()
        self.peak = max(self.peak, self.p.memory_info().rss)


def call(kind, fml, kw, data, workdir):
    extra = {"workdir": workdir} if workdir else {}
    if kind == "nn":
        return ms.match_nn(fml, data, verbose=False, **extra, **kw)
    return ms.match_cem(fml, data, verbose=False, **extra, **kw)


def main():
    key, path, out = sys.argv[1], sys.argv[2], sys.argv[3]
    workdir = sys.argv[sys.argv.index("--workdir") + 1] if "--workdir" in sys.argv else None
    kind, fml, kw = METHODS[key]
    # compile on a small slice (not timed)
    small = pl.scan_parquet(path).head(3000).collect().vstack(
        pl.scan_parquet(path).filter(pl.col("treat") == 0).head(30000).collect())
    call(kind, fml, kw, small, None)
    with Poll() as pm:
        t0 = time.perf_counter()
        m = call(kind, fml, kw, path, workdir)
        w = m.weights().select(["treated", "weight"]).filter(pl.col("weight") > 0).collect()
        secs = time.perf_counter() - t0
    mi = psutil.Process().memory_info()
    peak = getattr(mi, "peak_wset", None) or pm.peak
    res = dict(method=key, status="ok", match_seconds=secs,
               n_matched=int(w.height), n_matched_treated=int(w["treated"].sum()),
               peak_memory_gb=round(peak / 2**30, 2),
               match_incremental_gb=round((pm.peak - pm.base) / 2**30, 2),
               match_stream=ms.__version__ if hasattr(ms, "__version__") else None)
    pathlib.Path(out).write_text(json.dumps(res, indent=1))
    print(json.dumps(res))


if __name__ == "__main__":
    main()
