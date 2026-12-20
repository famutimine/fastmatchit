# One R MatchIt process: Rscript bench_r.R <csv> <method-key> <out.json> [steady]
# Same protocol as bench_py.py: package load timed separately, data loading excluded, one
# timed first call in this fresh process, then `steady` further calls; calls under 0.1 s
# are timed in batches (repeated until 0.5 s, at most 50) and reported per call. Wall and
# CPU (user + system) times are recorded. The start time of each call is written to
# <out.json>.progress so that a stopped process still documents how long the call ran.
args <- commandArgs(trailingOnly = TRUE)
t_imp <- proc.time()[["elapsed"]]
suppressMessages({library(MatchIt); library(jsonlite)})
import_seconds <- proc.time()[["elapsed"]] - t_imp
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
spec <- fromJSON(file.path(here, "methods.json"))
key <- args[2]
steady <- if (length(args) > 3) as.integer(args[4]) else 2L
progress <- paste0(args[3], ".progress")
d <- read.csv(args[1], stringsAsFactors = TRUE)
fml <- if (!is.null(spec$methods[[key]]$r_formula)) spec$methods[[key]]$r_formula else spec$formula
call_txt <- sprintf("matchit(%s, data = d, %s)", fml, spec$methods[[key]]$r)
expr <- parse(text = call_txt)[[1]]
do_summary <- isTRUE(spec$methods[[key]]$r_summary)
if (do_summary) m0 <- suppressWarnings(eval(expr))
once <- function() {
  writeLines(toJSON(list(call_start = as.numeric(Sys.time())), digits = NA, auto_unbox = TRUE), progress)
  gc()
  p0 <- proc.time()
  m <- suppressWarnings(if (do_summary) summary(m0) else eval(expr))
  p <- proc.time() - p0
  list(m = m, wall = p[["elapsed"]], cpu = p[["user.self"]] + p[["sys.self"]])
}
timed <- function() {
  r <- once()
  if (r$wall >= 0.1) return(c(r, b = 1))
  b <- as.integer(min(50, max(2, ceiling(0.5 / max(r$wall, 1e-3)))))
  tw <- 0; tc <- 0
  for (i in seq_len(b)) { r <- once(); tw <- tw + r$wall; tc <- tc + r$cpu }
  list(m = r$m, wall = tw / b, cpu = tc / b, b = b)
}
f <- once()
m <- f$m
st <- c(); stc <- c(); stb <- c()
for (i in seq_len(steady)) { r <- timed(); m <- r$m; st <- c(st, r$wall); stc <- c(stc, r$cpu); stb <- c(stb, r$b) }
if (do_summary) m <- m0
nz <- function(v) I(if (is.null(v)) numeric(0) else v)   # empty vectors stay JSON arrays
out <- list(first_seconds = f$wall, first_cpu = f$cpu, steady_seconds = nz(st), steady_cpu = nz(stc),
            steady_batch = nz(stb), import_seconds = import_seconds,
            n_matched = sum(m$weights > 0), weights = unname(m$weights), pid = Sys.getpid())
if (!is.null(m$subclass)) out$subclass <- as.integer(m$subclass)
if (!is.null(m$distance)) out$distance <- unname(m$distance)
writeLines(toJSON(out, digits = NA, na = "null", auto_unbox = TRUE), args[3])
