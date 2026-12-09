## Traces multi_siena from a fixed start (see multi_fixedstart.R): at every
## MCMC cycle (makeZsmall) the RNG state and thetaMat, and every vector of
## log likelihoods per group. Compare two libraries with multi_trace_cmp.
## Usage: Rscript dev/verify/multi_trace.R <prev.rds> <out.rds> <lib> [<lib>]
args <- commandArgs(trailingOnly = TRUE)
prevFile <- normalizePath(args[1], winslash = "/")
out <- args[2]
libs <- normalizePath(args[-(1:2)], winslash = "/")
.libPaths(c(libs, .libPaths()))
pkg <- if (requireNamespace("multiSiena", lib.loc = libs[1], quietly = TRUE))
	"multiSiena" else "RSiena"
library(pkg, character.only = TRUE, lib.loc = libs[1])
if (pkg == "multiSiena") library(RSiena)
ns <- asNamespace(pkg)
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
prev <- readRDS(prevFile)
Mu <- c(1, -1, 0.5, 0.2)
Sig <- matrix(0, 4, 4)
diag(Sig) <- 0.09
mcmc <- set_algorithm_mcmc(nprewarm = 2, nwarm = 5, nmain = 10,
	nrunMHBatches = 5, nImproveMH = 3, initgainGroupwise = 0)
cyc <- list()
lik <- list()
rec <- new.env()
rec$cyc <- list(); rec$lik <- list()
assign(".rec", rec, globalenv())
mz <- if (exists("makeZsmall", envir = ns, inherits = FALSE)) ns else
	asNamespace("RSiena")
trace("makeZsmall", quote({
	.rec$cyc[[length(.rec$cyc) + 1]] <- list(seed = .Random.seed,
		thetaMat = z$thetaMat, nrunMH = z$nrunMH)
}), where = mz, print = FALSE)
if (pkg == "multiSiena")
{
	trace("getProbabilitiesFromC", exit = quote({
		.rec$lik[[length(.rec$lik) + 1]] <- list(theta = z$thetaMat, seed = .Random.seed, sf = z$scaleFactors, pc = z$proposalCov, pc0 = z$proposalC0, mu = z$muTemp, sig = z$SigmaTemp,
			logp = returnValue()[[1]])
	}), where = ns, print = FALSE)
} else {
	trace("bayesLoglik", exit = quote({
		.rec$lik[[length(.rec$lik) + 1]] <- list(theta = z$thetaMat, seed = .Random.seed, sf = z$scaleFactors, pc = z$proposalCov, pc0 = z$proposalC0, mu = z$muTemp, sig = z$SigmaTemp,
			logp = returnValue())
	}), where = ns, print = FALSE)
}
rec$siena <- list()
## ROUNDSIGMA: the same proposal draws in both versions (see CHANGES 25.5)
if (nzchar(Sys.getenv("ROUNDSIGMA")))
	trace("mvrnorm", quote(Sigma <- round(Sigma, 10)), where = ns, print = FALSE)
trace("siena", exit = quote({
	.rec$siena[[length(.rec$siena) + 1]] <- returnValue()[c("theta",
		"dfra", "msf", "sf", "covtheta")]
}), where = asNamespace("RSiena"), print = FALSE)
invisible(capture.output(z <- multi_siena(data = multiData, effects = eff,
	control_algo = set_algorithm_saom(prML = 2, seed = 11),
	control_mcmc = mcmc, priorMu = Mu, priorSigma = Sig,
	priorKappa = 0.09, reductionFactor = 0.1, saveFreq = 0,
	prevAns = prev)))
saveRDS(list(cyc = rec$cyc, lik = rec$lik, siena = rec$siena), out)
cat(pkg, "cycles", length(rec$cyc), "loglik calls", length(rec$lik), "\n")
