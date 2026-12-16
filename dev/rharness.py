"""Run R MatchIt and return results for comparison."""
import json, subprocess, tempfile, os
import numpy as np, pandas as pd

RSCRIPT = os.environ.get("RSCRIPT", "Rscript")

def run_r(call, data_csv=os.environ.get("LALONDE_CSV", "lalonde.csv"), pre="", summary=True):
    outfile = tempfile.mktemp(suffix=".json")
    code = f"""
suppressMessages({{library(MatchIt); library(jsonlite)}})
d <- read.csv("{data_csv}", row.names = 1, stringsAsFactors = TRUE)
{pre}
t0 <- Sys.time()
m <- suppressWarnings({call})
el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
out <- list(weights = unname(m$weights), elapsed = el)
if (!is.null(m$distance)) out$distance <- unname(m$distance)
if (!is.null(m$subclass)) out$subclass <- as.integer(m$subclass)
if (!is.null(m$match.matrix)) {{ mm <- m$match.matrix; mm2 <- matrix(match(mm, rownames(d)) - 1L, nrow(mm)); mm2[is.na(mm2)] <- -1L; out$mm <- mm2; out$mm_rows <- match(rownames(mm), rownames(d)) - 1L }}
if ({'TRUE' if summary else 'FALSE'}) {{ s <- summary(m, improvement = TRUE); out$sum_all <- s$sum.all; out$sum_matched <- if (!is.null(s$sum.matched)) s$sum.matched else s$sum.across; out$rn <- rownames(out$sum_matched); out$nn <- s$nn }}
writeLines(toJSON(out, digits = NA, na = "null"), "{outfile}")
"""
    with tempfile.NamedTemporaryFile("w", suffix=".R", delete=False) as f:
        f.write(code)
        fn = f.name
    r = subprocess.run([RSCRIPT, fn], capture_output=True, text=True)
    os.unlink(fn)
    if r.returncode != 0:
        raise RuntimeError(r.stderr[-3000:])
    out = json.load(open(outfile))
    os.unlink(outfile)
    for k in ("weights", "distance", "subclass"):
        if k in out: out[k] = np.array([np.nan if v is None else v for v in out[k]], float)
    if "mm" in out: out["mm"] = np.array(out["mm"], np.int64).reshape(len(out["mm"]), -1) if len(out["mm"]) else np.zeros((0,1), np.int64)
    for k in ("sum_all", "sum_matched"):
        if k in out: out[k] = np.array([[np.nan if v is None else v for v in row] for row in out[k]], float)
    return out
