"""Write the large simulated data to Parquet for match-stream, which reads data from disk:
    python make_big_parquet.py <n_treated> <n_control> <out.parquet>

At the sizes that fit in memory (22 million units) the data are exactly those of
bench_big_one.py (simulate_big with seed 2026; the SHA-256 of the arrays equals the one stored
with the fastmatchit results). Larger data are written in blocks of one million rows with the
same generator and seed, so the treated block comes first, and the outcome is drawn per block
(the values then differ from simulate_big, which draws the outcome after all covariates).
The factors are stored as strings and as indicator variables (reference levels a and u) for
the score model. Prints the SHA-256 of the arrays and of the file.
"""
import hashlib
import json
import sys
import time

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0, __import__("pathlib").Path(__file__).parent.as_posix())
from big_data import LEVELS1, LEVELS2, P_CONT, _group, checksum, simulate_big  # noqa: E402


def to_table(df):
    t = {c: df[c].to_numpy() for c in df.columns if not isinstance(df[c].dtype, pd.CategoricalDtype)}
    for c, lev in (("cat1", LEVELS1), ("cat2", LEVELS2)):
        codes = df[c].cat.codes.to_numpy() if isinstance(df[c].dtype, pd.CategoricalDtype) else df[c]
        t[c] = lev[codes]
        for k, l in enumerate(lev[1:], start=1):
            t[f"{c}_{l}"] = (codes == k).astype(np.int8)
    return pa.table(t)


def main():
    nt, nc, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    t0 = time.perf_counter()
    if nt + nc <= 30_000_000:
        df = simulate_big(nt, nc)
        sha = checksum(df)
        pq.write_table(to_table(df), out, row_group_size=1_000_000)
    else:
        rng = np.random.default_rng(2026)
        h = hashlib.sha256()
        writer = None
        for grp, size in ((1, nt), (0, nc)):
            left = size
            while left:
                k = min(1_000_000, left)
                X, b1, b2, c1, c2 = _group(rng, k, grp == 1)
                treat = np.full(k, grp, np.int8)
                y = 1 + X[:, 0] - 0.5 * X[:, 1] + 2.0 * treat + rng.standard_normal(k)
                df = pd.DataFrame(X, columns=[f"x{i + 1}" for i in range(P_CONT)])
                df["b1"], df["b2"] = b1, b2
                df["cat1"] = pd.Categorical.from_codes(c1, LEVELS1)
                df["cat2"] = pd.Categorical.from_codes(c2, LEVELS2)
                df["treat"], df["y"] = treat, y
                h.update(checksum(df).encode())
                tab = to_table(df)
                if writer is None:
                    writer = pq.ParquetWriter(out, tab.schema)
                writer.write_table(tab, row_group_size=1_000_000)
                left -= k
        writer.close()
        sha = h.hexdigest()
    fh = hashlib.sha256()
    with open(out, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 24), b""):
            fh.update(chunk)
    print(json.dumps(dict(n_treated=nt, n_control=nc, data_sha256=sha, file_sha256=fh.hexdigest(),
                          seconds=round(time.perf_counter() - t0, 1))))


if __name__ == "__main__":
    main()
