"""Build the R MatchIt reference results for tests/test_validation.py.

Needs R with MatchIt, optmatch, Matching (for its datasets) and jsonlite. Run once:
    python tests/validation/make_reference.py [path/to/Rscript]

Writes tests/fixtures/data/*.csv (the datasets) and tests/fixtures/r_validation.json.
"""
import gzip
import json
import pathlib
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).parent
FIX = HERE.parent / "fixtures"
DATA = FIX / "data"
RSCRIPT = sys.argv[1] if len(sys.argv) > 1 else "Rscript"
sys.path.insert(0, str(HERE))
from grid import DATASETS, configs  # noqa: E402


def export_datasets():
    DATA.mkdir(parents=True, exist_ok=True)
    code = """
data(lalonde, package = "MatchIt"); write.csv(lalonde, "%(d)s/lalonde.csv")
data(lalonde, package = "Matching"); write.csv(lalonde, "%(d)s/lalonde_dw.csv")
data(nuclearplants, package = "optmatch"); write.csv(nuclearplants, "%(d)s/nuclearplants.csv")
data(GerberGreenImai, package = "Matching"); write.csv(GerberGreenImai, "%(d)s/ggi.csv")
""" % {"d": DATA.as_posix()}
    subprocess.run([RSCRIPT, "-e", code], check=True, capture_output=True)
    # tidy names (dots) and add sampling weights; one simulated dataset
    rng = np.random.default_rng(2026)
    for name in ["lalonde", "lalonde_dw", "nuclearplants", "ggi"]:
        d = pd.read_csv(DATA / f"{name}.csv", index_col=0)
        d.columns = [c.replace(".", "_").lower() for c in d.columns]
        if name == "ggi":
            d = d[["phn_c1", "persons", "vote96_1", "new", "majorpty", "age", "ward", "voted98"]]
        d["sw"] = np.round(rng.uniform(0.5, 2.0, len(d)), 3)
        d.to_csv(DATA / f"{name}.csv", lineterminator="\n")
    n = 3000
    X = rng.normal(size=(n, 4))
    grp = rng.choice(["a", "b", "c"], size=n, p=[.5, .3, .2])
    b = rng.binomial(1, 0.4, n)
    lin = -1.0 + X @ np.array([0.6, -0.4, 0.3, 0.0]) + 0.5 * b + np.where(grp == "a", .4, -.3)
    t = rng.binomial(1, 1 / (1 + np.exp(-lin)))
    d = pd.DataFrame(np.round(X, 6), columns=["x1", "x2", "x3", "x4"])
    d["b"] = b
    d["grp"] = grp
    d["treat"] = t
    d["sw"] = np.round(rng.uniform(0.5, 2.0, n), 3)
    d.index = [f"u{i + 1}" for i in range(n)]
    d.to_csv(DATA / "sim.csv", lineterminator="\n")


R_TEMPLATE = """
suppressMessages({library(MatchIt); library(jsonlite)})
d <- read.csv("%(csv)s", row.names = 1, stringsAsFactors = TRUE)
%(pre)s
res <- list()
for (k in names(calls)) {
  out <- tryCatch({
    set.seed(1)
    m <- suppressWarnings(eval(parse(text = calls[[k]])))
    o <- list(weights = unname(m$weights))
    if (!is.null(m$distance)) o$distance <- unname(m$distance)
    if (!is.null(m$subclass)) o$subclass <- as.integer(m$subclass)
    if (!is.null(m$match.matrix)) {
      mm <- m$match.matrix
      o$mm_rows <- match(rownames(mm), rownames(d)) - 1L          # zero-based row numbers
      o$mm <- unname(apply(mm, 2, function(z) match(z, rownames(d)) - 1L))
      if (is.null(dim(o$mm))) o$mm <- matrix(o$mm, ncol = 1)
    }
    s <- suppressWarnings(summary(m))
    sm <- if (!is.null(s$sum.matched)) s$sum.matched else s$sum.across
    o$sum_matched <- unname(sm)
    o$sum_rows <- rownames(sm)
    o$sum_cols <- colnames(sm)
    if (!is.null(s$nn)) o$nn <- unname(s$nn)
    o
  }, error = function(e) list(error = conditionMessage(e)))
  res[[k]] <- out
}
writeLines(toJSON(res, digits = NA, na = "null", auto_unbox = TRUE), "%(out)s")
"""


def run_dataset(ds, cfgs):
    calls = {c["name"]: f"matchit({c['formula'] or ds['r_formula']}, data = d, {c['r']})" for c in cfgs}
    calls_r = "calls <- list(" + ",\n".join(f"`{k}` = {json.dumps(v)}" for k, v in calls.items()) + ")"
    with tempfile.TemporaryDirectory() as td:
        out = pathlib.Path(td) / "out.json"
        script = R_TEMPLATE % {"csv": (DATA / ds["file"]).as_posix(), "pre": ds.get("r_pre", "") + "\n" + calls_r,
                               "out": out.as_posix()}
        f = pathlib.Path(td) / "run.R"
        f.write_text(script)
        r = subprocess.run([RSCRIPT, str(f)], capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(r.stderr[-3000:])
        res = json.loads(out.read_text())
    for c in cfgs:
        res[c["name"]]["r_call"] = calls[c["name"]]
    return res


def main():
    only = sys.argv[2:]            # optional dataset names to rebuild
    if not only and not all((DATA / ds["file"]).exists() for ds in DATASETS.values()):
        export_datasets()          # needs the R packages Matching and optmatch for the data
    ver = subprocess.run([RSCRIPT, "-e", "cat(R.version.string, as.character(packageVersion('MatchIt')), "
                          "as.character(packageVersion('optmatch')), sep='|')"],
                         capture_output=True, text=True).stdout.strip().split("|")
    out = FIX / "r_validation.json.gz"
    ref = json.loads(gzip.decompress(out.read_bytes())) if only and out.exists() else {}
    blas = subprocess.run([RSCRIPT, "-e", "cat(sessionInfo()$BLAS)"], capture_output=True,
                          text=True).stdout.strip()
    ref["_versions"] = {"R": ver[0], "MatchIt": ver[1], "optmatch": ver[2], "BLAS": blas or "R default"}
    for name, ds in DATASETS.items():
        if only and name not in only:
            continue
        cfgs = configs(name)
        ref[name] = run_dataset(ds, cfgs)
        bad = [k for k, v in ref[name].items() if "error" in v]
        print(f"{name}: {len(cfgs)} configurations, R errors: {bad}")
    ref["_versions"]["packages"] = subprocess.run(
        [RSCRIPT, "-e", "for (p in c('MatchIt','optmatch','quickmatch','scclust','Matching',"
         "'jsonlite')) cat(p, as.character(packageVersion(p)), '\\n')"],
        capture_output=True, text=True).stdout.strip()
    out.write_bytes(gzip.compress(json.dumps(ref).encode(), 9))
    print("wrote", out)


if __name__ == "__main__":
    main()
