## Test of adaptive direction sampling (ADS) in multi_siena: convergence
## judged by rstan's R-hat (rank-normalized split R-hat, Vehtari et al. 2021)
## and the bulk effective sample size, for
##   std    K independent runs of the usual algorithm (seeds 1..K),
##   fixed  one run with adsChains = K, fixed gamma (2.38/sqrt(2d)),
##   random one run with adsChains = K, gamma drawn for every proposal
##          (uniform between 0.5 and 1.5 times that gamma).
## With adsGamma = NULL, gamma starts at 2.38/sqrt(2d) and is adapted during
## the warming phase (fixed in the main phase). The DE acceptance is shown for
## the first warming iterations and for the main phase: it depends on how far
## the chains are from the stationary region and on the step length.
## The draws are those of the main phase (after nwarm) of mu, eta and the
## variances in Sigma; for ADS of all members (z$adsThinPosteriorMu, ...).
## Usage: Rscript dev/verify/ads_rhat.R <lib> <rstan lib> [model] [K] [nmain]
##          [nbrNodes] [out.rds|-] [seed0]
##   seeds: seed0 + 1, ..., seed0 + K for std, seed0 + 1 for the ADS runs.
##   model  B: 8 groups of 5 actors (tests/multiSiena.R), random density,
##             reciprocity, transitive triplets, constant egoX (fast);
##          S: 6 groups of 25 actors (the two halves of the s50 actors,
##             waves 1 -> 2, 2 -> 3 and 1 -> 3), random density, reciprocity,
##             transitive triplets, constant egoX;
##          M: 6 groups of 50 actors (multi_profile.R).
##   nmain should be at least nwarm + 5 (20 + 5 for B, 10 + 5 for M): else
##   initializeBayes changes it, and assigns nmain in the global environment
##   (potential bug 13; the variables here have other names for that reason).
## Prints per method: max R-hat, min bulk ESS, time, ESS per minute, and the
## acceptance rates of the differential evolution proposals.
args <- commandArgs(trailingOnly = TRUE)
## <lib> may be several libraries separated by ";": with multiSiena in one
## of them (the original code: multiSiena 1.2.40 with RSiena 1.6.14),
## multi_siena is that of multiSiena; it has no adaptive direction sampling.
lib <- normalizePath(strsplit(args[1], ";")[[1]], winslash = "/")
toolsLib <- normalizePath(args[2], winslash = "/")
model <- if (length(args) >= 3) args[3] else "B"
K <- if (length(args) >= 4) as.integer(args[4]) else 4L
nMainArg <- if (length(args) >= 5) as.integer(args[5]) else 100L
nodes <- if (length(args) >= 6) as.integer(args[6]) else 1L
out <- if (length(args) >= 7 && args[7] != "-") args[7] else NA
seed0 <- if (length(args) >= 8) as.integer(args[8]) else 0L
.libPaths(c(lib, .libPaths()))
useMulti <- nzchar(system.file(package = "multiSiena", lib.loc = lib))
if (useMulti) library(multiSiena, lib.loc = lib) else
	library(RSiena, lib.loc = lib)
library(rstan, lib.loc = c(toolsLib, .libPaths()))
old <- setwd(tempdir())
on.exit(setwd(old))

if (model == "B")
{
	mData <- list()
	for (i in 1:8)
	{
		net <- as_dependent_rsiena(array(c(smallNetworks[[1]],
			smallNetworks[[i + 1]]), dim = c(5, 5, 2)), allowOnly = FALSE)
		num <- as_covariate_rsiena(rep(i, 5), warn = FALSE)
		mData[[i]] <- make_data_rsiena(net, num)
	}
	multiData <- make_group_rsiena(mData)
	eff <- make_specification(multiData)
	eff <- set_effect(eff, density, random = TRUE, verbose = FALSE)
	eff <- set_effect(eff, recip, random = TRUE, verbose = FALSE)
	eff <- set_effect(eff, transTrip, random = TRUE, verbose = FALSE)
	eff <- set_effect(eff, egoX, covar1 = "num", verbose = FALSE)
	Mu <- c(1, -1, 0.5, 0.2)
	Sig <- diag(0.09, 4)
	kappa <- 0.09
	nrunMHBatches <- 10
	nWarmArg <- 20
} else if (model == "S")
{
	set.seed(42)
	mData <- list()
	waves <- list(s501, s502, s503)
	pairs <- list(c(1, 2), c(2, 3), c(1, 3))
	g <- 0
	for (half in list(1:25, 26:50))
	{
		for (pr in pairs)
		{
			g <- g + 1
			net <- sienaDependent(array(c(waves[[pr[1]]][half, half],
				waves[[pr[2]]][half, half]), dim = c(25, 25, 2)))
			x <- coCovar(round(rnorm(25, g / 3), 2))
			mData[[g]] <- sienaDataCreate(net, x)
		}
	}
	multiData <- sienaGroupCreate(mData)
	eff <- getEffects(multiData)
	eff <- setEffect(eff, density, random = TRUE, verbose = FALSE)
	eff <- setEffect(eff, recip, random = TRUE, verbose = FALSE)
	eff <- setEffect(eff, transTrip, random = TRUE, verbose = FALSE)
	eff <- setEffect(eff, egoX, interaction1 = "x", verbose = FALSE)
	Mu <- c(3, -2, 2, 0.3)
	Sig <- diag(c(1, 0.25, 0.25, 0.1))
	kappa <- 0.1
	nrunMHBatches <- 10
	nWarmArg <- 10
} else
{
	set.seed(42)
	mData <- list()
	waves <- list(s501, s502, s503)
	for (g in 1:6)
	{
		w <- if (g <= 3) 1 else 2
		net <- sienaDependent(array(c(waves[[w]], waves[[w + 1]]),
			dim = c(50, 50, 2)))
		x <- coCovar(round(rnorm(50, g / 3), 2))
		mData[[g]] <- sienaDataCreate(net, x)
	}
	multiData <- sienaGroupCreate(mData)
	eff <- getEffects(multiData)
	eff <- setEffect(eff, density, random = TRUE, verbose = FALSE)
	eff <- setEffect(eff, recip, random = TRUE, verbose = FALSE)
	eff <- setEffect(eff, transTrip, random = TRUE, verbose = FALSE)
	eff <- setEffect(eff, egoX, interaction1 = "x", verbose = FALSE)
	Mu <- c(4, -2, 2, 0.3)
	Sig <- diag(c(1, 0.25, 0.25, 0.1))
	kappa <- 0.1
	nrunMHBatches <- 10
	nWarmArg <- 10
}

## Environment variables (Step 27 evaluation):
##   ADS_NIMPROVE  nImproveMH ("default": that of the library; else 20)
##   ADS_METHODS   methods to run, e.g. "std,random" (default all three)
##   ADS_BATCHES   nrunMHBatches (thinning; default as above; "default":
##                 that of the library)
##   ADS_MULT      mult of set_algorithm_saom (ML MH steps per batch;
##                 default that of the library, 5)
envOr <- function(name, default)
{
	v <- Sys.getenv(name)
	if (v == "") default else v
}
nImproveArg <- envOr("ADS_NIMPROVE", "20")
methods <- strsplit(envOr("ADS_METHODS", "std,fixed,random"), ",")[[1]]
batchesArg <- envOr("ADS_BATCHES", as.character(nrunMHBatches))
multArg <- envOr("ADS_MULT", "default")
run <- function(seed, adsChains = 1, adsGammaRandom = FALSE)
{
	extra <- list()
	if (nImproveArg != "default") extra$nImproveMH <- as.integer(nImproveArg)
	if (batchesArg != "default") extra$nrunMHBatches <- as.integer(batchesArg)
	# (the ADS arguments only for ADS: the original code does not have them)
	if (adsChains > 1)
	{
		extra$adsChains <- adsChains
		extra$adsGammaRandom <- adsGammaRandom
	}
	mcmc <- do.call(set_algorithm_mcmc, c(list(nprewarm = 5,
		nwarm = nWarmArg, nmain = nMainArg,
		initgainGroupwise = 0), extra))
	t0 <- proc.time()[["elapsed"]]
	invisible(capture.output(z <- multi_siena(data = multiData,
		effects = eff, control_algo = do.call(set_algorithm_saom,
		c(list(prML = 2, seed = seed), if (multArg != "default")
		list(mult = as.numeric(multArg)))), control_mcmc = mcmc, priorMu = Mu, priorSigma = Sig,
		priorKappa = kappa, reductionFactor = 0.1, saveFreq = 0,
		nbrNodes = nodes)))
	z$elapsed <- proc.time()[["elapsed"]] - t0
	z
}

## draws: array [iteration, chain, parameter] of the main phase
stack3 <- function(d)
{
	if (length(unique(lapply(d, dim))) != 1)
	{
		print(lapply(d, dim))
		stop("draws differ in size")
	}
	aperm(array(unlist(d), c(dim(d[[1]]), length(d))), c(1, 3, 2))
}
## (for ADS the main rows of each chain: z$nmain is that of all chains)
mainRows <- function(z) (z$nwarm + 1):(z$nwarm +
	if (is.null(z$adsNmainPerChain)) z$nmain else z$adsNmainPerChain)
drawsStd <- function(zs)
{
	one <- function(z)
	{
		r <- mainRows(z)
		cbind(z$ThinPosteriorMu[r, , drop = FALSE],
			z$ThinPosteriorEta[r, , drop = FALSE],
			t(apply(z$ThinPosteriorSigma[r, , , drop = FALSE], 1, diag)))
	}
	d <- lapply(zs, one)
	stack3(d)
}
drawsADS <- function(z)
{
	r <- mainRows(z)
	d <- lapply(seq_len(dim(z$adsThinPosteriorMu)[3]), function(k)
		cbind(z$adsThinPosteriorMu[r, , k, drop = TRUE],
			matrix(z$adsThinPosteriorEta[r, , k], length(r)),
			t(apply(array(z$adsThinPosteriorSigma[r, , , k],
				dim(z$adsThinPosteriorSigma)[1:3][c(1, 2, 3)] - c(dim(z$adsThinPosteriorSigma)[1] - length(r), 0, 0)),
				1, diag))))
	stack3(d)
}
summarize <- function(label, draws, elapsed, z = NULL)
{
	np <- dim(draws)[3]
	rhat <- sapply(1:np, function(j) Rhat(draws[, , j]))
	ess <- sapply(1:np, function(j) ess_bulk(draws[, , j]))
	cat(sprintf("%-7s max R-hat %.3f  (> 1.01: %d of %d)  min ESS %6.1f  time %6.1f s  ESS/min %6.1f\n",
		label, max(rhat), sum(rhat > 1.01), np, min(ess), elapsed,
		60 * min(ess) / elapsed))
	if (!is.null(z))
	{
		# acceptance depends on the distance to the stationary region and on
		# the step length, so: first warming iterations against main phase
		a <- z$adsThinAcceptance
		w <- 1:min(3, z$nwarm)
		cat(sprintf("        DE acceptance varying/eta: first warming %.3f/%.3f, main %.3f/%.3f; gamma factor %s\n",
			mean(a[w, 1]), mean(a[w, 2]), mean(a[mainRows(z), 1]),
			mean(a[mainRows(z), 2]),
			paste(round(z$adsGammaFactor, 3), collapse = "/")))
	}
	list(rhat = rhat, ess = ess, elapsed = elapsed,
		mean = apply(draws, 3, mean), sd = apply(draws, 3, sd))
}

cat(sprintf("model %s, K = %d, nmain = %d, nbrNodes = %d, seed0 = %d, nImproveMH %s, nrunMHBatches %s, mult %s\n",
	model, K, nMainArg, nodes, seed0, nImproveArg, batchesArg, multArg))
res <- list()
if ("std" %in% methods)
{
	zs <- lapply(seed0 + 1:K, function(s) run(s))
	res$std <- summarize("std", drawsStd(zs), sum(sapply(zs, `[[`, "elapsed")))
	res$stdBayesAcc <- sapply(zs, function(z)
		colMeans(z$ThinBayesAcceptances[mainRows(z), , drop = FALSE],
		na.rm = TRUE))
	res$stdShiftAcc <- sapply(zs, function(z)
		if (is.null(z$shiftProposals)) NA else
			z$shiftAccepts / max(1, z$shiftProposals))
	cat("std: acceptance (main) groups mean", round(mean(res$stdBayesAcc[
		1:(nrow(res$stdBayesAcc) - 2), ]), 3), " eta",
		round(mean(res$stdBayesAcc[nrow(res$stdBayesAcc) - 1, ]), 3),
		" shift", round(mean(res$stdShiftAcc), 3), "\n")
}
if ("fixed" %in% methods)
{
	zf <- run(seed0 + 1, adsChains = K)
	res$fixed <- summarize("fixed", drawsADS(zf), zf$elapsed, zf)
}
if ("random" %in% methods)
{
	zr <- run(seed0 + 1, adsChains = K, adsGammaRandom = TRUE)
	res$random <- summarize("random", drawsADS(zr), zr$elapsed, zr)
}
cat("posterior means:\n")
print(round(do.call(rbind, lapply(res[intersect(c("std", "fixed", "random"),
	names(res))], `[[`, "mean")), 3))
if (!is.na(out)) saveRDS(res, out)
