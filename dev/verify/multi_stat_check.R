## Statistical comparison of multi_siena versions (results cannot be
## bit-identical to multiSiena 1.2.40, see CHANGES_robert.md step 25).
## Model B of multi_baseline.R with longer chains, for several seeds;
## saves posterior means and standard deviations of mu, eta and Sigma.
##
## Usage: Rscript dev/verify/multi_stat_check.R <out.rds> <nbrNodes> <lib> [<lib>]
## Other seeds: environment variable MULTI_SEEDS, e.g. "505,606".
## Compare with dev/verify/multi_stat_compare.R.

args <- commandArgs(trailingOnly = TRUE)
out <- args[1]
nodes <- as.integer(args[2])
libs <- normalizePath(args[-(1:2)], winslash = "/")
.libPaths(c(libs, .libPaths()))
pkg <- if (requireNamespace("multiSiena", lib.loc = libs[1], quietly = TRUE))
	"multiSiena" else "RSiena"
library(pkg, character.only = TRUE, lib.loc = libs[1])
if (pkg == "multiSiena") library(RSiena)
cat("package", pkg, as.character(packageVersion(pkg, lib.loc = libs[1])),
	"nbrNodes", nodes, "\n")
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
Mu <- c(1, -1, 0.5, 0.2)
Sig <- matrix(0, 4, 4)
diag(Sig) <- 0.09
mcmc <- set_algorithm_mcmc(nprewarm = 5, nwarm = 20, nmain = 300,
	nrunMHBatches = 10, nImproveMH = 20, initgainGroupwise = 0)
## ROUNDSIGMA: round the covariance matrices of mvrnorm to 1e-10 (calibration,
## CHANGES 25.5): the same process, other draws.
if (nzchar(Sys.getenv("ROUNDSIGMA")))
	trace("mvrnorm", quote(Sigma <- round(Sigma, 10)), where = asNamespace(pkg),
		print = FALSE)
res <- list()
seeds <- c(101, 202, 303, 404)
if (nzchar(Sys.getenv("MULTI_SEEDS")))
	seeds <- as.integer(strsplit(Sys.getenv("MULTI_SEEDS"), ",")[[1]])
for (seed in seeds)
{
	t0 <- proc.time()[["elapsed"]]
	invisible(capture.output(z <- multi_siena(data = multiData, effects = eff,
		control_algo = set_algorithm_saom(prML = 2, seed = seed),
		control_mcmc = mcmc, priorMu = Mu, priorSigma = Sig,
		priorKappa = 0.09, reductionFactor = 0.1, saveFreq = 0,
		nbrNodes = nodes)))
	secs <- proc.time()[["elapsed"]] - t0
	main <- -(1:(z$nwarm))
	if (is.null(z$nwarm)) main <- seq_len(nrow(z$ThinPosteriorMu))
	mu <- z$ThinPosteriorMu[main, , drop = FALSE]
	eta <- z$ThinPosteriorEta[main, , drop = FALSE]
	sig <- t(apply(z$ThinPosteriorSigma[main, , , drop = FALSE], 1, diag))
	res[[as.character(seed)]] <- list(secs = secs,
		mean = c(colMeans(mu), colMeans(eta), colMeans(sig)),
		sd = c(apply(mu, 2, sd), apply(eta, 2, sd), apply(sig, 2, sd)),
		accept = mean(z$ThinBayesAcceptances[main, ]))
	cat(sprintf("seed %d: %.1f s\n", seed, secs))
}
saveRDS(res, out)
