"""Write the first-divergence triplets of covariate-distance nearest-neighbor cases, for the
R-side distance check (tests/validation/r_ties.R).
Usage: python tests/validation/tie_triplets.py OUT.csv LEDGER.csv [LEDGER.csv ...]
Ledgers from several platforms can be combined; identical triplets are written once."""
import pathlib
import sys

import pandas as pd

HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE))
from grid import DATASETS, configs  # noqa: E402

COV_METRICS = ("mahalanobis", "robust_mahalanobis", "euclidean", "scaled_euclidean")


def main(out, ledgers):
    rows = []
    for f in ledgers:
        led = pd.read_csv(f)
        for _, r in led.iterrows():
            if r.get("method") != "nearest" or pd.isna(r.get("div_unit")):
                continue
            cfg = {c["name"]: c for c in configs(r.dataset)}[r.config]
            py = cfg["py"]
            ds = DATASETS[r.dataset]
            lhs, rhs = [x.strip() for x in (cfg["formula"] or ds["formula"]).split("~")]
            if isinstance(py.get("distance"), str) and py["distance"] in COV_METRICS:
                metric, cov = py["distance"], rhs
            elif "mahvars" in py:
                metric, cov = "mahalanobis", " + ".join(py["mahvars"])
            else:
                continue                                  # score-based: checked from R scores
            rows.append(dict(key=f"{r.dataset}/{r.config}", dataset=r.dataset,
                             file=str((HERE.parent / "fixtures" / "data" / ds["file"]).resolve()),
                             treat=lhs, rhs=cov, metric=metric, unit=int(r.div_unit),
                             py_control=int(r.div_py_control), r_control=int(r.div_r_control)))
    df = pd.DataFrame(rows).drop_duplicates()
    if df["key"].duplicated().any():
        raise SystemExit(f"platforms disagree on the first divergence: {df[df.key.duplicated(keep=False)]}")
    df.to_csv(out, index=False)
    print(df.to_string())


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
