## Checks the threaded parts of multi_siena (nbrNodes >= 2).
##
## Model B of multi_baseline.R (8 groups, fixed effects eta), started from a
## given prevAns, so that the initial multi-group estimation is skipped and
## everything that depends on nbrNodes is in the Bayesian part.
## 1. Log likelihoods in threads: bayesLoglik is forced to use 4 threads
##    (trace) while everything else is serial; the result must be IDENTICAL
##    to the serial run, since the log likelihoods use no random numbers.
## 2. nbrNodes = 2 and nbrNodes = 3 must be IDENTICAL (one random stream per
##    group and period, seeded in order from R's generator), and a second run
##    with nbrNodes = 2 IDENTICAL to the first.
## 3. The number of log likelihood calls (bayesLoglik) with the stored
##    values of currentLoglik, against the four per MCMC step before.
##
## Usage: Rscript dev/verify/multi_threads_check.R <library>

args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
Sys.setenv(R_LIBS = paste(c(lib, Sys.getenv("R_LIBS")), collapse = ";"))
.libPaths(c(lib, .libPaths()))
library(RSiena, lib.loc = lib)
ns <- asNamespace("RSiena")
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
eff <- set_effect(eff, density, random = TRUE)
eff <- set_effect(eff, recip, random = TRUE)
eff <- set_effect(eff, transTrip, random = TRUE)
eff <- set_effect(eff, egoX, covar1 = "num")
Mu <- c(1, -1, 0.5, 0.2)
Sig <- matrix(0, 4, 4)
diag(Sig) <- 0.09
quiet <- function(expr)
{
	v <- NULL
	invisible(capture.output(v <- expr))
	v
}
prev <- quiet(siena(multiData, effects = eff, batch = TRUE, silent = TRUE,
	control_algo = set_algorithm_saom(n3 = 500, seed = 531, cond = FALSE,
		firstg = 0.05),
	control_out = set_output_saom(lessMem = TRUE), thetaBound = Inf))
mcmc <- set_algorithm_mcmc(nprewarm = 3, nwarm = 5, nmain = 20,
	nrunMHBatches = 6, nImproveMH = 10, initgainGroupwise = 0)
run <- function(nodes)
{
	t0 <- proc.time()[["elapsed"]]
	z <- quiet(multi_siena(data = multiData, effects = eff,
		control_algo = set_algorithm_saom(prML = 2, seed = 531),
		control_mcmc = mcmc, priorMu = Mu, priorSigma = Sig,
		priorKappa = 0.09, reductionFactor = 0.1, saveFreq = 0,
		prevAns = prev, nbrNodes = nodes))
	cat(sprintf("nbrNodes = %d: %.1f s\n", nodes,
		proc.time()[["elapsed"]] - t0))
	z[c("ThinParameters", "ThinPosteriorMu", "ThinPosteriorEta",
		"ThinPosteriorSigma", "ThinBayesAcceptances", "theta", "thetaMat",
		"scaleFactors", "scaleFactorEta")]
}
same <- function(a, b) identical(a, b)

## 3. calls of bayesLoglik and of the MCMC steps (bayesChainSteps)
nLoglik <- 0
nSteps <- 0
trace("bayesLoglik", quote(nLoglik <<- nLoglik + 1), where = ns,
	print = FALSE)
trace("bayesChainSteps", quote(nSteps <<- nSteps + 1), where = ns,
	print = FALSE)
serial <- run(1)
untrace("bayesLoglik", where = ns)
untrace("bayesChainSteps", where = ns)
cat(sprintf("MCMC steps %d, log likelihood calls %d (%.2f per step; %d before)\n",
	nSteps, nLoglik, nLoglik / nSteps, 4L * nSteps))

## 1. threaded log likelihoods only
trace("bayesLoglik", quote(z$bayesThreads <- 4L), where = ns, print = FALSE)
loglikThreads <- run(1)
untrace("bayesLoglik", where = ns)
ok1 <- same(serial, loglikThreads)
cat("1. log likelihoods in 4 threads IDENTICAL to serial:", ok1, "\n")

## 2. nbrNodes
t2 <- run(2)
t3 <- run(3)
t2b <- run(2)
ok2 <- same(t2, t3) && same(t2, t2b)
cat("2. nbrNodes 2 == 3 == 2 (again):", ok2, "\n")
cat("   nbrNodes 2 differs from serial (other random numbers):",
	!same(t2, serial), "\n")
cat("   posterior means of mu, serial and nbrNodes = 2:\n")
print(round(rbind(serial = colMeans(serial$ThinPosteriorMu[-(1:5), ]),
	nodes2 = colMeans(t2$ThinPosteriorMu[-(1:5), ])), 3))

cat("\nTHREADS:", if (ok1 && ok2) "OK" else "FAILED", "\n")
