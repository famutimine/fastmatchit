# Independent numerical check. Simulate a range of overlap and separation patterns.
args <- commandArgs(TRUE)
set.seed(113)
for (i in 1:40) {
    n <- 800L
    x <- rnorm(n)
    a <- rbinom(n, 1, .25)
    b <- rbinom(n, 1, .08)
    y <- rbinom(n, 1, pcauchy(.7*x - a + b))
    if (i %% 4 == 1) y[b == 1] <- 0
    if (i %% 4 == 2) y[b == 1] <- 1
    w <- if (i <= 20) rep(1,n) else sample(1:4,n,TRUE)
    fit <- glm(y ~ x + a + b, family=binomial("cauchit"), weights=w)
    writeBin(cbind(1,x,a,b,y,w,fitted(fit)) |> as.double(),file.path(args[1],paste0(i,".bin")),endian="little")
    cat(i,fit$iter,fit$converged,"\n")
}
