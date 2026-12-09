## Reference runs of the Bayesian estimation (multi_siena), for checking
## the integration of multiSiena into RSiena.
##
## Runs, all with fixed seeds:
##  A  the model of multiSiena's tests/estimateSiena.R (10 groups, 3 random
##     effects), plus shortBayesResults, plotPostMeansMDS, test_parameter,
##     print, summary and simulate;
##  B  the model of the multi_siena help page (8 groups, a group-level
##     covariate, fixed effects eta and interactions), longer chains;
##  C  as B with nbrNodes = 2;
##  D  continuation of A with prevBayes;
##  E  as A with storeScores, and multi_glue(A, E); E2 as A with storeAll.
## C, D and E2 stop with an error in multiSiena 1.2.40; the error is stored.
## Saves the numerical results and printed output to <out>.
##
## Usage: Rscript dev/verify/multi_baseline.R <out.rds> <library> [<library>]
##  multi_siena is taken from multiSiena if that is installed in one of the
##  libraries (the original package), else from RSiena.

args <- commandArgs(trailingOnly = TRUE)
out <- normalizePath(args[1], winslash = "/", mustWork = FALSE)
libs <- normalizePath(args[-1], winslash = "/")
Sys.setenv(R_LIBS = paste(c(libs, Sys.getenv("R_LIBS")), collapse = ";"))
.libPaths(c(libs, .libPaths()))
useMulti <- nzchar(system.file(package = "multiSiena", lib.loc = libs))
if (useMulti) library(multiSiena, lib.loc = libs) else
	library(RSiena, lib.loc = libs)
cat("multi_siena from", if (useMulti) "multiSiena" else "RSiena",
	format(packageVersion(if (useMulti) "multiSiena" else "RSiena")), "\n")
old <- setwd(tempdir())
on.exit(setwd(old))

## the numerical results of a sienaBayesFit object
keep <- c("ThinParameters", "ThinPosteriorMu", "ThinPosteriorEta",
	"ThinPosteriorSigma", "ThinBayesAcceptances", "ThinnedScores", "theta",
	"thetaMat", "muTemp", "SigmaTemp", "scaleFactors", "scaleFactor0",
	"scaleFactorEta", "nImproveIters", "priorMu", "priorSigma", "priorDf",
	"proposalCov", "proposalC0eta", "Kelley", "postSigma", "sumBasicRates",
	"acceptances", "MHacceptances", "MHrejections", "StorePosteriorMu",
	"StorePosteriorEta", "StorePosteriorSigma", "nrunMH", "nwarm", "nmain",
	"effectName", "TruNumPars", "p1", "p2")
numbers <- function(z)
{
	r <- unclass(z)[intersect(keep, names(z))]
	r$initialTheta <- z$initialResults$theta
	r
}
printed <- function(expr) capture.output(expr)

timed <- function(label, expr)
{
	t0 <- proc.time()[["elapsed"]]
	v <- expr
	cat(sprintf("%-3s %6.1f s\n", label, proc.time()[["elapsed"]] - t0))
	v
}
quiet <- function(expr)
{
	v <- NULL
	invisible(capture.output(v <- expr))
	v
}

res <- list()

## A
mData <- list()
for (i in 1:10)
{
	net <- as_dependent_rsiena(array(c(smallNetworks[[1]],
		smallNetworks[[4*i+1]]), dim = c(5, 5, 2)), allowOnly = FALSE)
	mData[[i]] <- make_data_rsiena(net)
}
multiData <- make_group_rsiena(mData)
eff.p <- make_specification(multiData)
eff.p <- set_effect(eff.p, density, random = TRUE)
eff.p <- set_effect(eff.p, recip, random = TRUE)
eff.p <- set_effect(eff.p, transTrip, random = TRUE)
Mu <- c(1, -1, 0.5, 0.2)
Sig <- matrix(0, 4, 4)
diag(Sig) <- 0.09
alg_mcmc <- set_algorithm_mcmc(nprewarm = 2, nwarm = 5, nmain = 10,
	nrunMHBatches = 5, nImproveMH = 2, initgainGroupwise = 0)
alg_alg <- set_algorithm_saom(seed = 123, prML = 2)
zA <- timed("A", quiet(multi_siena(data = multiData, effects = eff.p,
	control_algo = alg_alg, control_mcmc = alg_mcmc, priorMu = Mu,
	priorSigma = Sig, priorKappa = 0.09, reductionFactor = 0.1, saveFreq = 0,
	silentstart = TRUE)))
res$A <- numbers(zA)
res$A_print <- printed(print(zA))
res$A_summary <- printed(summary(zA))
res$A_short <- shortBayesResults(zA)
res$A_mds <- quiet(plotPostMeansMDS(zA, method = 1, excludeRates = FALSE)$points)
mbt <- test_parameter(zA, c(2, 3))
res$A_test <- unclass(mbt)
res$A_testprint <- printed(print(mbt, descriptives = TRUE))
res$A_pm <- extract_posteriorMeans(zA)
simdat <- timed("Asim", quiet(simulate(zA, data = multiData, nsim = 10,
	seed = 123)))
res$A_sim <- lapply(simdat, function(s) s$sims)

## B
mDataB <- list()
for (i in 1:8)
{
	net <- as_dependent_rsiena(array(c(smallNetworks[[1]],
		smallNetworks[[i+1]]), dim = c(5, 5, 2)), allowOnly = FALSE)
	num <- as_covariate_rsiena(rep(i, 5), warn = FALSE)
	mDataB[[i]] <- make_data_rsiena(net, num)
}
multiDataB <- make_group_rsiena(mDataB)
effB <- make_specification(multiDataB)
effB <- set_effect(effB, density, random = TRUE)
effB <- set_effect(effB, recip, random = TRUE)
effB <- set_effect(effB, transTrip, random = TRUE)
effB <- set_effect(effB, egoX, covar1 = "num")
effB <- set_interaction(effB, list(egoX, recip), covar1 = c("num", ""))
effB <- set_interaction(effB, list(egoX, transTrip), covar1 = c("num", ""))
alg_ml <- set_algorithm_saom(prML = 2, seed = 531)
alg_mcmcB <- set_algorithm_mcmc(nprewarm = 5, nwarm = 10, nmain = 30,
	nrunMHBatches = 10, nImproveMH = 20, initgainGroupwise = 0)
runB <- function(nodes)
	quiet(multi_siena(data = multiDataB, effects = effB,
		control_algo = alg_ml, control_mcmc = alg_mcmcB, priorMu = Mu,
		priorSigma = Sig, priorKappa = 0.09, reductionFactor = 0.1,
		silentstart = TRUE, saveFreq = 0, nbrNodes = nodes))
zB <- timed("B", runB(1))
res$B <- numbers(zB)
res$B_summary <- printed(summary(zB))
tf <- tempfile(fileext = ".tex")
quiet(multi_siena_table(zB, filename = tf))
res$B_table <- readLines(tf)

## C
## (multiSiena 1.2.40 stops here with an error: its maxlikec uses parRapply)
res$C <- tryCatch(numbers(timed("C", runB(2))),
	error = function(e) paste("error:", conditionMessage(e)))

## D
alg_mcmcD <- set_algorithm_mcmc(nprewarm = 2, nwarm = 5, nmain = 10,
	nrunMHBatches = 5, nImproveMH = 2, initgainGroupwise = 0)
## (multiSiena 1.2.40 stops here with an error: endPhase1 is not defined
## with prevBayes)
res$D <- tryCatch(numbers(timed("D", quiet(multi_siena(data = multiData,
	effects = eff.p, control_algo = set_algorithm_saom(seed = 7, prML = 2),
	control_mcmc = alg_mcmcD, prevBayes = zA, saveFreq = 0)))),
	error = function(e) paste("error:", conditionMessage(e)))

## E (same seed as A; storing the scores must not change the chain)
runE <- function(all, scores)
	quiet(multi_siena(data = multiData, effects = eff.p,
		control_algo = set_algorithm_saom(seed = 123, prML = 2),
		control_mcmc = alg_mcmc, priorMu = Mu, priorSigma = Sig,
		priorKappa = 0.09, reductionFactor = 0.1, saveFreq = 0,
		storeAll = all, storeScores = scores))
zE <- timed("E", runE(FALSE, TRUE))
res$E <- numbers(zE)
res$AE <- numbers(quiet(multi_glue(zA, zE, nwarm2 = 5)))
## (multiSiena 1.2.40 stops with an error for storeAll = TRUE: the
## dimensions of z$acceptances and zm$accepts do not match)
res$E2 <- tryCatch(numbers(timed("E2", runE(TRUE, FALSE))),
	error = function(e) paste("error:", conditionMessage(e)))

saveRDS(res, out)
cat("saved", out, "\n")
