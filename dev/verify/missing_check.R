## Identity check with missing tie values and structural values (method of
## moments, 3 waves), for changes to the statistics of a simulated period.
## Usage: Rscript dev/verify/missing_check.R <lib> <out.rds>
## (RSIENA_THREADS=k sets options(RSiena.threads = k))
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
library(RSiena, lib.loc = lib)
if (nzchar(Sys.getenv("RSIENA_THREADS")))
{
	options(RSiena.threads = as.integer(Sys.getenv("RSIENA_THREADS")))
}
old <- setwd(tempdir()); on.exit(setwd(old))
set.seed(42)
w1 <- s501; w2 <- s502; w3 <- s503
w2[sample(2500, 40)] <- NA                      # missing ties
w3[cbind(1:10, 11:20)] <- 11                    # structural ones
w2[cbind(21:30, 31:40)] <- 10                   # structural zeros
diag(w2) <- 0; diag(w3) <- 0
fr <- sienaDependent(array(c(w1, w2, w3), dim = c(50, 50, 3)))
alc <- coCovar(s50a[, 1])
d <- sienaDataCreate(fr, alc)
e <- includeEffects(getEffects(d), transTrip)
e <- includeEffects(e, egoX, altX, simX, interaction1 = "alc")
e <- includeEffects(e, RateX, type = "rate", interaction1 = "alc")
alg <- sienaAlgorithmCreate(nsub = 2, n3 = 300, seed = 99, projname = NULL)
a <- siena07(alg, data = d, effects = e, batch = TRUE, silent = TRUE)
cat("A theta", round(a$theta, 4), "\n")
## B: missing ties only (no structural values, no rate effects)
v2 <- s502; v2[sample(2500, 40)] <- NA; diag(v2) <- 0
fr2 <- sienaDependent(array(c(s501, v2, s503), dim = c(50, 50, 3)))
d2 <- sienaDataCreate(fr2)
e2 <- includeEffects(getEffects(d2), transTrip)
b <- siena07(alg, data = d2, effects = e2, batch = TRUE, silent = TRUE)
cat("B theta", round(b$theta, 4), "\n")
saveRDS(list(A = list(theta = a$theta, covtheta = a$covtheta, sf = a$sf),
	B = list(theta = b$theta, covtheta = b$covtheta, sf = b$sf)), args[2])
