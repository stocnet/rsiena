## Bridge sampling in phase 3 of maximum likelihood (experimental options
## lrt and bridge1 of the algorithm object) used the function entropy() of
## sienaRI.r (1 - the entropy of a probability distribution) instead of the
## normalized entropy of its importance weights, which had the same name.
library(RSiena)
stopifnot(isTRUE(all.equal(RSiena:::weightsEntropy(rep(3, 4)), 1)),
	isTRUE(all.equal(RSiena:::weightsEntropy(c(5, 1, 1, 1)),
		-sum(c(5, 1, 1, 1) / 8 * log(c(5, 1, 1, 1) / 8)) / log(4))))
d <- sienaDataCreate(sienaDependent(array(c(s501, s502), dim = c(50, 50, 2))))
e <- includeEffects(getEffects(d), transTrip)
alg <- sienaAlgorithmCreate(maxlike = TRUE, nsub = 1, n3 = 30,
	projname = NULL, seed = 2)
fit <- siena07(alg, data = d, effects = e, batch = TRUE, silent = TRUE)
alg$lrt <- TRUE
alg$bridge1 <- TRUE
alg$thetaEnd <- fit$theta + c(0, 0.2, -0.2, 0.1)
r <- suppressMessages(siena07(alg, data = d, effects = e, batch = TRUE,
	silent = TRUE, prevAns = fit))
stopifnot(isTRUE(all.equal(r$bridgeEntropy, RSiena:::weightsEntropy(r$w1))))
