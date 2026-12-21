# R-side distances at the first divergent nearest-neighbor decision, for configurations that
# match on covariates (Mahalanobis and related distances, or mahvars). Uses MatchIt's own
# covariate transformation, so the distances are those MatchIt itself compares.
# Usage: Rscript tests/validation/r_ties.R TRIPLETS.csv OUT.json
# TRIPLETS.csv columns: key, dataset, file, treat, rhs, metric, unit, py_control, r_control
# (zero-based row numbers), written by tests/validation/tie_triplets.py
args <- commandArgs(trailingOnly = TRUE)
suppressMessages({library(MatchIt); library(jsonlite)})
tr <- read.csv(args[1], stringsAsFactors = FALSE)
here <- dirname(normalizePath(args[1]))
out <- list()
for (k in seq_len(nrow(tr))) {
  s <- tr[k, ]
  d <- read.csv(s$file, row.names = 1, stringsAsFactors = TRUE)
  if (s$dataset == "ggi") d$ward <- factor(d$ward)
  X <- MatchIt:::transform_covariates(as.formula(paste("~", s$rhs)), d, method = s$metric,
                                      treat = d[[s$treat]])
  dis <- function(j) sqrt(sum((X[s$unit + 1, ] - X[j + 1, ])^2))
  a <- dis(s$py_control); b <- dis(s$r_control)
  # the JSON numbers carry 15 significant digits; the exact doubles are also stored in
  # hexadecimal, and their difference is computed here before any serialization
  out[[s$key]] <- list(unit = s$unit, py_control = s$py_control, r_control = s$r_control,
                       d_py_control = a, d_r_control = b,
                       d_py_control_hex = sprintf("%a", a), d_r_control_hex = sprintf("%a", b),
                       difference = sprintf("%.17g", b - a), metric = s$metric)
}
out[["_versions"]] <- list(R = R.version.string, MatchIt = as.character(packageVersion("MatchIt")))
writeLines(toJSON(out, digits = NA, auto_unbox = TRUE), args[2])
