# R reference for estimate_effect(): on fastmatchit's own matched sets (identical units,
# weights, subclasses), fit lm() and compute the average comparison twice:
#  (a) marginaleffects::avg_comparisons(), as in MatchIt's "Estimating Effects" vignette;
#  (b) the same contrast by hand: c = target-weighted mean of X(1) - X(0), se = sqrt(c'Vc),
#      V from sandwich (vcovCL HC1 for clusters, vcovHC otherwise, vcov() for "iid").
# Usage: Rscript tests/effect_reference.R INDIR OUT.json   (INDIR from tests/effect_export.py)
args <- commandArgs(trailingOnly = TRUE)
suppressMessages({library(sandwich); library(jsonlite)})
have_me <- requireNamespace("marginaleffects", quietly = TRUE)
cases <- fromJSON(file.path(args[1], "cases.json"))
vfun <- function(fit, md, vc) {
  if (vc == "iid") return(vcov(fit))
  if (startsWith(vc, "~")) {
    cl <- all.vars(as.formula(vc))
    return(vcovCL(fit, cluster = md[, cl, drop = FALSE], type = "HC1"))
  }
  vcovHC(fit, type = vc)
}
res <- list()
for (k in names(cases)) {
  cs <- cases[[k]]
  md <- read.csv(file.path(args[1], paste0(k, ".csv")), stringsAsFactors = TRUE)
  md$race <- factor(md$race, levels = c("black", "hispan", "white"))
  fit <- lm(as.formula(cs$formula), data = md, weights = weights)
  tgt <- switch(cs$target, ATT = md$treat == 1, ATC = md$treat == 0, ATE = rep(TRUE, nrow(md)))
  d1 <- md; d1$treat <- 1; d0 <- md; d0$treat <- 0
  tt <- delete.response(terms(fit))
  X1 <- model.matrix(tt, d1, contrasts.arg = fit$contrasts)
  X0 <- model.matrix(tt, d0, contrasts.arg = fit$contrasts)
  b <- coef(fit); ok <- !is.na(b)
  w <- md$weights[tgt] / sum(md$weights[tgt])
  cc <- colSums((X1[tgt, ok, drop = FALSE] - X0[tgt, ok, drop = FALSE]) * w)
  V <- vfun(fit, md, cs$vcov)
  o <- list(manual_estimate = sum(cc * b[ok]), manual_se = sqrt(drop(t(cc) %*% V %*% cc)))
  if (have_me) {
    vme <- if (cs$vcov == "iid") TRUE else if (startsWith(cs$vcov, "~")) as.formula(cs$vcov) else cs$vcov
    ac <- marginaleffects::avg_comparisons(fit, variables = "treat", vcov = vme,
                                           newdata = md[tgt, ], wts = "weights")
    o$me_estimate <- ac$estimate; o$me_se <- ac$std.error
  }
  res[[k]] <- o
}
res[["_versions"]] <- list(R = R.version.string,
  sandwich = as.character(packageVersion("sandwich")),
  marginaleffects = if (have_me) as.character(packageVersion("marginaleffects")) else "not installed")
writeLines(toJSON(res, digits = NA, auto_unbox = TRUE), args[2])
