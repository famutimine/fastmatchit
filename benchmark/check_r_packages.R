# Preflight for the replication: every R namespace used by the benchmark (MatchIt, optmatch,
# quickmatch, scclust, Matching, rgenoud, highs), by the effect references (sandwich,
# marginaleffects, clubSandwich) and by the drivers (jsonlite) must load. Prints each
# version next to the version used in the paper; exits with status 1 if any is missing.
want <- c(MatchIt = "4.8.2", optmatch = "0.10.8", quickmatch = "0.2.3", scclust = "0.2.5",
          Matching = "4.10-15", rgenoud = "5.9-0.11", highs = "1.15.1-2", sandwich = "3.1-3",
          marginaleffects = "1.0.0", clubSandwich = "0.7.1", jsonlite = NA)
cat("R", as.character(getRversion()), "\n")
missing <- character(0)
for (p in names(want)) {
  if (!requireNamespace(p, quietly = TRUE)) {
    cat(sprintf("%-16s MISSING\n", p)); missing <- c(missing, p); next
  }
  v <- packageDescription(p)$Version
  same <- is.na(want[[p]]) || packageVersion(p) == package_version(want[[p]])
  note <- if (same) "" else sprintf("(paper: %s)", want[[p]])
  cat(sprintf("%-16s %-10s %s\n", p, v, note))
}
if (length(missing)) {
  cat("missing:", paste(missing, collapse = ", "), "\n")
  quit(status = 1)
}
