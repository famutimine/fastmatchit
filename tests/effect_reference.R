suppressMessages({library(MatchIt); library(sandwich)})
data("lalonde", package="MatchIt")
f <- treat ~ age + educ + race + married + nodegree + re74 + re75
gcomp <- function(fit, d, target, V) {
  d1 <- d; d1$treat <- 1; d0 <- d; d0$treat <- 0
  tt <- delete.response(terms(fit))
  X1 <- model.matrix(tt, d1, contrasts.arg = fit$contrasts); X0 <- model.matrix(tt, d0, contrasts.arg = fit$contrasts)
  b <- coef(fit); ok <- !is.na(b)
  w <- d$weights[target]; w <- w/sum(w)
  cc <- colSums((X1[target, ok, drop=FALSE] - X0[target, ok, drop=FALSE]) * w)
  c(est = sum(cc*b[ok]), se = sqrt(drop(t(cc) %*% V %*% cc)))
}
run <- function(md, form, est, vc) {
  fit <- lm(form, data = md, weights = weights)
  V <- vc(fit)
  tgt <- switch(est, ATT = md$treat == 1, ATC = md$treat == 0, ATE = rep(TRUE, nrow(md)))
  gcomp(fit, md, tgt, V)
}
fi <- re78 ~ treat * (age + educ + race + married + nodegree + re74 + re75)
m <- matchit(f, data = lalonde); md <- match.data(m)
r1 <- run(md, fi, "ATT", function(x) vcovCL(x, cluster = md$subclass))
r2 <- run(md, re78 ~ treat, "ATT", function(x) vcovCL(x, cluster = md$subclass))
mr <- matchit(f, data = lalonde, replace = TRUE, ratio = 2); mdr <- match.data(mr)
r3 <- run(mdr, fi, "ATT", function(x) vcovHC(x, type = "HC3"))
gm <- get_matches(mr)
r4 <- run(gm, fi, "ATT", function(x) vcovCL(x, cluster = gm[, c("subclass","id")]))
mf <- matchit(f, data = lalonde, method = "full", estimand = "ATE"); mdf <- match.data(mf)
r5 <- run(mdf, fi, "ATE", function(x) vcovCL(x, cluster = mdf$subclass))
r6 <- run(md, fi, "ATT", function(x) vcovHC(x, type = "HC1"))
r7 <- run(md, fi, "ATT", function(x) vcov(x))
r8 <- run(mdf, fi, "ATE", function(x) vcovHC(x, type = "HC2"))
print(rbind(r1, r2, r3, r4, r5, r6, r7, r8), digits = 10)
mdf$id <- NULL
write.csv(data.frame(row = rownames(mdf), weights = mdf$weights, subclass = as.integer(mdf$subclass)), "mdf.csv", row.names = FALSE)
