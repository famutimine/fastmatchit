# Installs every R package used by the benchmark, the validation references and the effect
# references (CRAN, pinned to the versions used in the paper where the archive has them).
# Check the result with: Rscript benchmark/check_r_packages.R
pkgs <- c(MatchIt = "4.8.2", optmatch = "0.10.8", quickmatch = "0.2.3", scclust = "0.2.5",
          Matching = "4.10-15", rgenoud = "5.9-0.11", highs = "1.15.1-2", sandwich = "3.1-3",
          marginaleffects = "1.0.0", clubSandwich = "0.7.1", jsonlite = NA)
repos <- "https://cloud.r-project.org"
lib <- Sys.getenv("R_LIBS_USER")
if (!dir.exists(lib)) dir.create(lib, recursive = TRUE)
.libPaths(c(lib, .libPaths()))
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes", repos = repos, lib = lib)
for (p in names(pkgs)) {
  v <- pkgs[[p]]
  have <- requireNamespace(p, quietly = TRUE) && (is.na(v) || as.character(packageVersion(p)) == v)
  if (!have) {
    if (is.na(v)) install.packages(p, repos = repos, lib = lib)
    else tryCatch(remotes::install_version(p, version = v, repos = repos, lib = lib, upgrade = "never"),
                  error = function(e) install.packages(p, repos = repos, lib = lib))
  }
}
cat("R packages ready:", paste(sprintf("%s %s", names(pkgs), sapply(names(pkgs), function(p) as.character(packageVersion(p)))), collapse = ", "), "\n")
