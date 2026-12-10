## Maximum likelihood with the "move" step (prML = 2) for a model with only
## a behavior variable. The move step asked whether the two ministeps are
## neighbours by casting both to network ministeps; for behavior ministeps
## the cast gave a null pointer and R crashed.
library(RSiena)
beh <- sienaDependent(s50a, type = "behavior")
dat <- sienaDataCreate(beh)
eff <- getEffects(dat)
alg <- sienaAlgorithmCreate(projname = NULL, seed = 1, maxlike = TRUE,
	n3 = 50, nsub = 1, prML = 2)
fit <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
stopifnot(all(is.finite(fit$theta)))
