## multi_siena (model B of multi_baseline.R) from a fixed start: the same
## prevAns object (saved once) for every library, so that the startup
## estimation is skipped. Saves the thinned chains, to see how far two
## versions agree before random-number paths diverge.
## Usage: Rscript dev/verify/multi_fixedstart.R <prev.rds> <out.rds> <seed> <lib> [<lib>]
args <- commandArgs(trailingOnly = TRUE)
prevFile <- normalizePath(args[1], winslash = "/", mustWork = FALSE)
out <- args[2]
seed <- as.integer(args[3])
libs <- normalizePath(args[-(1:3)], winslash = "/")
.libPaths(c(libs, .libPaths()))
pkg <- if (requireNamespace("multiSiena", lib.loc = libs[1], quietly = TRUE))
	"multiSiena" else "RSiena"
library(pkg, character.only = TRUE, lib.loc = libs[1])
if (pkg == "multiSiena") library(RSiena)
old <- setwd(tempdir())
on.exit(setwd(old))
mData <- list()
for (i in 1:8)
{
	net <- as_dependent_rsiena(array(c(smallNetworks[[1]],
		smallNetworks[[i+1]]), dim = c(5, 5, 2)), allowOnly = FALSE)
	num <- as_covariate_rsiena(rep(i, 5), warn = FALSE)
	mData[[i]] <- make_data_rsiena(net, num)
}
multiData <- make_group_rsiena(mData)
eff <- make_specification(multiData)
eff <- set_effect(eff, density, random = TRUE, verbose = FALSE)
eff <- set_effect(eff, recip, random = TRUE, verbose = FALSE)
eff <- set_effect(eff, transTrip, random = TRUE, verbose = FALSE)
eff <- set_effect(eff, egoX, covar1 = "num", verbose = FALSE)
if (file.exists(prevFile))
{
	prev <- readRDS(prevFile)
} else {
	invisible(capture.output(prev <- siena(multiData, effects = eff,
		batch = TRUE, silent = TRUE, thetaBound = Inf,
		control_algo = set_algorithm_saom(n3 = 500, seed = 531,
			cond = FALSE, firstg = 0.05),
		control_out = set_output_saom(lessMem = TRUE))))
	saveRDS(prev, prevFile)
}
Mu <- c(1, -1, 0.5, 0.2)
Sig <- matrix(0, 4, 4)
diag(Sig) <- 0.09
mcmc <- set_algorithm_mcmc(nprewarm = 5, nwarm = 20, nmain = 100,
	nrunMHBatches = 10, nImproveMH = 20, initgainGroupwise = 0)
invisible(capture.output(z <- multi_siena(data = multiData, effects = eff,
	control_algo = set_algorithm_saom(prML = 2, seed = seed),
	control_mcmc = mcmc, priorMu = Mu, priorSigma = Sig,
	priorKappa = 0.09, reductionFactor = 0.1, saveFreq = 0,
	prevAns = prev)))
saveRDS(z[c("initialTheta", "scaleFactors", "scaleFactorEta",
	"ThinPosteriorMu", "ThinPosteriorEta", "ThinPosteriorSigma",
	"ThinParameters", "ThinBayesAcceptances")], out)
