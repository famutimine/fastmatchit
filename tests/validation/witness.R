# Binary exchange preserves full floating point precision. Row positions are zero based.
args <- commandArgs(TRUE)
ds <- args[1]
f <- as.formula(args[2])
d <- read.csv(args[3], row.names = 1, stringsAsFactors = TRUE)
if (ds == "ggi") d$ward <- factor(d$ward)
library(MatchIt)
stopifnot(as.character(packageVersion("MatchIt")) == "4.8.2",
          as.character(packageVersion("scclust")) == "0.2.5",
          as.character(packageVersion("distances")) == "0.1.13")
put <- function(n, x) writeBin(as.double(x), n, endian = "little")
getv <- function(n) readBin(n, "double", nrow(d), endian = "little")
t <- d[[all.vars(f)[1]]]
if (args[4] == "seeds") {
    obj <- distances::distances(cbind(getv("score")))
    put("join", distances::nearest_neighbor_search(obj, 1L,
        search_indices = as.integer(getv("seeds")) + 1L) - 1L)
} else {
    m <- matchit(f, data = d, method = "quick")
    put("score", m$distance)
    obj <- distances::distances(cbind(m$distance))
    nn <- integer(length(t))
    # scclust 0.2.5 fills each candidate list from the end (nng_core.c).
    for (i in 0:1) {
        nn[t == i] <- distances::nearest_neighbor_search(obj, 1L,
            query_indices = which(t == i), search_indices = rev(which(t != i)))
    }
    put("nn", nn - 1L)
    if (ds == "ggi") {
        m <- matchit(f, data = d, link = "cauchit")
        put("cauchit", m$distance)
        put("fit", c(m$model$iter, m$model$converged, m$model$deviance))
        cross <- matchit(f, data = d, distance = getv("python"), m.order = "largest")
        put("cross", match(cross$match.matrix[, 1], rownames(d)) - 1L)
        put("strata", matchit(f, data = d, method = "cem")$subclass)
        put("coordinates", MatchIt:::transform_covariates(reformulate(all.vars(f)[-1]),
            d, treat = t, method = "mahalanobis"))
    }
}

