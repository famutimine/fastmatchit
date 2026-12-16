# Installs the R packages used by the benchmark (CRAN, pinned to the versions validated).
pkgs <- c(MatchIt = "4.8.2", optmatch = "0.10.8", quickmatch = NA, jsonlite = NA)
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
