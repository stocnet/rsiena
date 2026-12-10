## multi_siena() for one group (it stopped: "needs data for two or more
## groups"). All estimated parameters have the prior N(priorMu, priorSigma);
## the rates a prior centered at their initial estimates.
library(RSiena)
setwd(tempdir())
unlink("PartialBayesResult.RData")
net <- as_dependent_rsiena(array(c(s501, s502, s503), dim = c(50, 50, 3)))
d <- make_data_rsiena(net)
eff <- make_specification(d)
eff <- set_effect(eff, transTrip)
mc <- set_algorithm_mcmc(nprewarm = 5, nwarm = 10, nmain = 30,
	nrunMHBatches = 5)
res <- multi_siena(data = d, effects = eff,
	control_algo = set_algorithm_saom(seed = 1), control_mcmc = mc,
	priorMu = rep(0, 5), priorSigma = 4 * diag(5), saveFreq = 0)
stopifnot(inherits(res, "sienaBayesFit"), isTRUE(res$oneGroup))
## saveFreq = 0: no file (one was written after phase 2 regardless)
stopifnot(!file.exists("PartialBayesResult.RData"))
## the posterior draws of the parameters (these were all 0)
post <- res$ThinPosteriorMu[-(1:10), ]
stopifnot(all(is.finite(post)), all(apply(post, 2, sd) > 0))
## the prior of the rates: centered at their initial estimates
init <- res$initialResults$theta
stopifnot(isTRUE(all.equal(as.vector(res$priorMu[1:2]), init[1:2])))
## objective function parameters close to the method of moments estimates
se <- sqrt(diag(res$initialResults$covtheta))
stopifnot(all(abs(colMeans(post)[3:5] - init[3:5]) < 3 * se[3:5]))

## output: no between-group columns or global parameters
out <- capture.output(print(res))
stopifnot(any(grepl("(one group)", out, fixed = TRUE)),
	!any(grepl("across all groups", out)))
out <- capture.output(summary(res, allGroups = TRUE))
stopifnot(any(grepl("for one group", out)), !any(grepl("Prior Df", out)))
sbr <- shortBayesResults(res)
stopifnot(all(is.na(sbr$postSdBetween)),
	isTRUE(all.equal(sbr$postMeanGlobal, unname(colMeans(post)))))
stopifnot(nrow(extract_posteriorMeans(res, verbose = FALSE)) == 1)
msg <- tryCatch({plotPostMeansMDS(res); ""},
	error = function(e) conditionMessage(e))
stopifnot(grepl("two or more groups", msg))
## get_priors() for the effects of one group: all estimated effects in
## priorMu, no eta
pr <- get_priors(eff)
stopifnot(length(pr$priorMu) == 5, length(pr$priorSigEta) == 0)
