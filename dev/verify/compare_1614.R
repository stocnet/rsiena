## Speed of RSiena 1.6.14 and 1.7.1 on the same models (dev/CHANGES_robert.md
## section 22). Uses only functions that are in both versions; multi_siena is
## taken from multiSiena if that is installed in one of the libraries (for
## 1.6.14: multiSiena 1.2.40).
##
## Usage: Rscript dev/verify/compare_1614.R <out.rds> <library> [<library>]
## The n = 300 model is dev/verify/bench_large.R, run separately.
args <- commandArgs(trailingOnly = TRUE)
out <- normalizePath(args[1], winslash = "/", mustWork = FALSE)
libs <- normalizePath(args[-1], winslash = "/")
.libPaths(c(libs, .libPaths()))
library(RSiena, lib.loc = libs)
useMulti <- nzchar(system.file(package = "multiSiena", lib.loc = libs))
if (useMulti) library(multiSiena, lib.loc = libs)
version <- format(packageVersion("RSiena"))
cat("RSiena", version, if (useMulti) "with multiSiena", "\n")
old <- setwd(tempdir())

res <- list()
run <- function(name, expr)
{
	t0 <- proc.time()[[3]]
	z <- expr
	t <- proc.time()[[3]] - t0
	theta <- if (!is.null(z$theta)) z$theta else colMeans(z$ThinPosteriorMu)
	se <- if (!is.null(z$covtheta)) sqrt(diag(z$covtheta)) else
		apply(z$ThinPosteriorMu, 2, sd)
	res[[name]] <<- list(t = t, theta = theta, se = se)
	cat(sprintf("%-10s %7.2f s\n", name, t))
}
quietly <- function(expr) { invisible(capture.output(v <- expr)); v }

net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))

## 1. method of moments, one network (default algorithm)
d1 <- sienaDataCreate(net)
e1 <- includeEffects(getEffects(d1), transTrip, cycle3, inPop)
run("MoM", siena07(sienaAlgorithmCreate(seed = 1, projname = NULL),
	data = d1, effects = e1, batch = TRUE, silent = TRUE))

## 2. network and behaviour (default algorithm)
drink <- sienaDependent(s50a, type = "behavior")
d2 <- sienaDataCreate(net, drink)
e2 <- includeEffects(getEffects(d2), transTrip, cycle3)
e2 <- includeEffects(e2, egoX, altX, simX, interaction1 = "drink")
e2 <- includeEffects(e2, avAlt, name = "drink", interaction1 = "net")
run("Behavior", siena07(sienaAlgorithmCreate(seed = 2, projname = NULL),
	data = d2, effects = e2, batch = TRUE, silent = TRUE))

## 3. two networks (default algorithm)
set.seed(5)
flip <- function(m) { m2 <- t(m); i <- sample(length(m2), 150)
	m2[i] <- 1 - m2[i]; diag(m2) <- 0; m2 }
adv <- sienaDependent(array(c(flip(s501), flip(s502), flip(s503)),
	dim = c(50, 50, 3)))
d3 <- sienaDataCreate(net, adv)
e3 <- includeEffects(getEffects(d3), transTrip, name = "net")
e3 <- includeEffects(e3, crprod, name = "adv", interaction1 = "net")
e3 <- includeEffects(e3, crprod, name = "net", interaction1 = "adv")
run("TwoNets", siena07(sienaAlgorithmCreate(seed = 3, projname = NULL),
	data = d3, effects = e3, batch = TRUE, silent = TRUE))

## 4. maximum likelihood
run("ML", siena07(sienaAlgorithmCreate(maxlike = TRUE, nsub = 2, n3 = 200,
	seed = 4, projname = NULL), data = d1, effects = e1, batch = TRUE,
	silent = TRUE))

## 5. method of moments, 4 processes (1.6.14: PSOCK cluster; 1.7.1 threads)
run("MoM4", siena07(sienaAlgorithmCreate(seed = 1, projname = NULL),
	data = d1, effects = e1, batch = TRUE, silent = TRUE, useCluster = TRUE,
	nbrNodes = 4))

## 6. Bayesian estimation: 6 groups of 25 actors
set.seed(42)
w <- list(s501, s502, s503); mData <- list(); g <- 0
for (half in list(1:25, 26:50)) for (pr in list(c(1, 2), c(2, 3), c(1, 3)))
{
	g <- g + 1
	nn <- sienaDependent(array(c(w[[pr[1]]][half, half],
		w[[pr[2]]][half, half]), dim = c(25, 25, 2)))
	mData[[g]] <- sienaDataCreate(nn, x = coCovar(round(rnorm(25, g / 3), 2)))
}
gd <- sienaGroupCreate(mData)
eg <- getEffects(gd)
eg <- setEffect(eg, density, random = TRUE, verbose = FALSE)
eg <- setEffect(eg, recip, random = TRUE, verbose = FALSE)
eg <- setEffect(eg, transTrip, random = TRUE, verbose = FALSE)
eg <- setEffect(eg, egoX, interaction1 = "x", verbose = FALSE)
run("Bayes", quietly(multi_siena(data = gd, effects = eg,
	control_algo = set_algorithm_saom(prML = 2, seed = 2026),
	control_mcmc = set_algorithm_mcmc(nprewarm = 5, nwarm = 10, nmain = 100,
		initgainGroupwise = 0), priorMu = c(3, -2, 2, 0.3),
	priorSigma = diag(c(1, 0.25, 0.25, 0.1)), priorKappa = 0.1,
	reductionFactor = 0.1, saveFreq = 0)))

setwd(old)
saveRDS(list(version = version, res = res), out)
