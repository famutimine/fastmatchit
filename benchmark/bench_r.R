# One R MatchIt run: Rscript bench_r.R <csv> <method-key> <out.json>
# Prints timing of matchit() (or summary()) only; data loading is excluded.
args <- commandArgs(trailingOnly = TRUE)
suppressMessages({library(MatchIt); library(jsonlite)})
spec <- fromJSON(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "methods.json"))
key <- args[2]
d <- read.csv(args[1], stringsAsFactors = TRUE)
m_args <- spec$methods[[key]]$r
call_txt <- sprintf("matchit(%s, data = d, %s)", spec$formula, m_args)
gc()
t0 <- proc.time()[["elapsed"]]
m <- suppressWarnings(eval(parse(text = call_txt)))
el <- proc.time()[["elapsed"]] - t0
if (isTRUE(spec$methods[[key]]$r_summary)) {
  t0 <- proc.time()[["elapsed"]]
  s <- summary(m)
  el <- proc.time()[["elapsed"]] - t0
}
out <- list(seconds = el, n_matched = sum(m$weights > 0), weights = unname(m$weights))
if (!is.null(m$subclass)) out$subclass <- as.integer(m$subclass)
if (!is.null(m$distance)) out$distance <- unname(m$distance)
writeLines(toJSON(out, digits = NA, na = "null", auto_unbox = TRUE), args[3])
