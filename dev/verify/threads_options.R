## Checks the options that now also run in threads with nbrNodes (Step 31):
##  1. finite differences (method of moments): determinism, the threaded
##     repeat is used, agreement with serial and PSOCK within MC error;
##  2. returnChains / returnChangeContributions (method of moments): the same
##     structure as serial, all n3 iterations stored, sienaRIDynamics works;
##  3. ML returnChains: the same structure as serial;
##  4. ML lrt: one log likelihood per phase 3 iteration, equal to the
##     likelihood of the stored chain recomputed by getLikelihoods; the
##     threaded getLikelihoods is identical to the serial one;
##  5. ML phase2imp (importance sampling in phase 2): runs, getLikelihoods
##     threaded identical to serial;
##  6. multi_siena storeScores: bayesScores identical to
##     getProbabilitiesFromC(z, getScores = TRUE)[[2]], serial and threads.
##
## Usage: Rscript dev/verify/threads_options.R <library path>

args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
Sys.setenv(R_LIBS = paste(c(lib, Sys.getenv("R_LIBS")), collapse = ";"))
.libPaths(c(lib, .libPaths()))
library(RSiena, lib.loc = lib)
old <- setwd(tempdir())
on.exit(setwd(old))
ok <- list()
quiet <- function(expr)
{
	v <- NULL
	invisible(capture.output(v <- expr))
	v
}

fr <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
drink <- sienaDependent(s50a, type = "behavior")
dNet <- sienaDataCreate(fr)
eNet <- includeEffects(getEffects(dNet), transTrip)
dBeh <- sienaDataCreate(fr, drink)
eBeh <- includeEffects(getEffects(dBeh), transTrip)
eBeh <- includeEffects(eBeh, egoX, altX, simX, interaction1 = "drink")
eBeh <- includeEffects(eBeh, avAlt, name = "drink", interaction1 = "fr")

## counts calls of an internal function
counter <- new.env()
countCalls <- function(name)
{
	orig <- get(name, envir = asNamespace("RSiena"))
	counter[[name]] <- 0L
	assignInNamespace(name, function(...)
	{
		counter[[name]] <- counter[[name]] + 1L
		orig(...)
	}, "RSiena")
	invisible(orig)
}

est <- function(alg, data, eff, nodes, cl = NULL, ...)
	quiet(siena07(alg, data = data, effects = eff, batch = TRUE, silent = TRUE,
		nbrNodes = nodes, useCluster = nodes > 1, cl = cl, ...))
dmax <- function(a, ref) max(abs(a$theta - ref$theta) / ref$se)

cat("\n===== 1. finite differences =====\n")
algFD <- function(seed) sienaAlgorithmCreate(nsub = 2, n3 = 300, seed = seed,
	findiff = TRUE, projname = NULL)
origThr <- countCalls("simstats0cThreaded")
t0 <- proc.time()[[3]]
fd2a <- est(algFD(1357), dBeh, eBeh, 2)
tThr <- proc.time()[[3]] - t0
nThr <- counter$simstats0cThreaded
assignInNamespace("simstats0cThreaded", origThr, "RSiena")
fd2b <- est(algFD(1357), dBeh, eBeh, 2)
t0 <- proc.time()[[3]]
fd1 <- est(algFD(1357), dBeh, eBeh, 1)
tSer <- proc.time()[[3]] - t0
fd1b <- est(algFD(2468), dBeh, eBeh, 1)
t0 <- proc.time()[[3]]
fdP <- est(algFD(1357), dBeh, eBeh, 2, cl = parallel::makeCluster(2))
tPs <- proc.time()[[3]] - t0
fd4 <- est(algFD(1357), dBeh, eBeh, 4)
ok$fd_det <- identical(fd2a$theta, fd2b$theta) &&
	identical(fd2a$covtheta, fd2b$covtheta)
ok$fd_threaded <- nThr > 100
cat(sprintf("threaded calls %d; deterministic %s\n", nThr, ok$fd_det))
cat(sprintf("max|dtheta|/se vs serial: serial seed2 %.3f, threads 2 %.3f, threads 4 %.3f, psock 2 %.3f\n",
	dmax(fd1b, fd1), dmax(fd2a, fd1), dmax(fd4, fd1), dmax(fdP, fd1)))
cat(sprintf("time: serial %.1fs, threads 2 %.1fs, psock 2 %.1fs\n", tSer, tThr,
	tPs))
ok$fd_agree <- dmax(fd2a, fd1) < 3 && dmax(fd4, fd1) < 3

cat("\n===== 2. chains and change contributions (method of moments) =====\n")
algC <- sienaAlgorithmCreate(nsub = 1, n2start = 50, n3 = 40, seed = 11,
	projname = NULL)
shape <- function(x) rapply(x, function(y) paste(class(y)[1], length(y) > 0),
	how = "unlist")
for (opt in c("chains", "cc"))
{
	args <- if (opt == "chains") list(returnChains = TRUE) else
		list(returnChangeContributions = TRUE)
	s <- do.call(est, c(list(algC, dBeh, eBeh, 1), args))
	t <- do.call(est, c(list(algC, dBeh, eBeh, 4), args))
	elt <- if (opt == "chains") "chain" else "changeContributions"
	a <- s[[elt]]
	b <- t[[elt]]
	## threads round the phase 3 iterations up to a multiple of the threads
	shapes <- function(x) sort(unique(unlist(lapply(x[[1]][[1]][[1]],
		function(m) if (is.list(m)) paste(shape(m), collapse = " ") else
			paste(class(m)[1], paste(dim(m), collapse = "x"))))))
	sameShape <- length(b) >= length(a) && length(b) < length(a) + 4 &&
		identical(lengths(a[[1]]), lengths(b[[1]])) &&
		identical(shapes(a), shapes(b))
	if (opt == "cc")
	{
		sameShape <- sameShape && identical(names(attributes(a[[1]][[1]][[1]])),
			names(attributes(b[[1]][[1]][[1]])))
	}
	ms <- function(x) mean(sapply(x, function(i) length(i[[1]][[1]])))
	cat(sprintf("%-6s iterations serial %d threads %d; same structure %s; mean ministeps period 1: serial %.1f threads %.1f\n",
		opt, length(a), length(b), sameShape, ms(a), ms(b)))
	ok[[paste0("mom_", opt)]] <- sameShape
	if (opt == "cc")
	{
		ri <- tryCatch(quiet(interpret_size_dynamics(dBeh, ans = t,
			theta = t$theta, algorithm = algC, effects = eBeh, depvar = "fr",
			useChangeContributions = TRUE)), error = function(e) e)
		ok$ridynamics <- !inherits(ri, "error")
		cat("interpret_size_dynamics on threaded change contributions:",
			if (ok$ridynamics) "OK" else conditionMessage(ri), "\n")
	}
}

cat("\n===== 3. ML returnChains =====\n")
algML <- function(seed, n3 = 60, ...) sienaAlgorithmCreate(maxlike = TRUE,
	nsub = 1, n2start = 20, n3 = n3, seed = seed, projname = NULL, ...)
for (df in c(FALSE, TRUE))
{
	s <- est(algML(5), dNet, eNet, 1, returnChains = TRUE,
		returnDataFrame = df)
	t <- est(algML(5), dNet, eNet, 2, returnChains = TRUE,
		returnDataFrame = df)
	sameShape <- length(s$chain) == length(t$chain) &&
		identical(lengths(s$chain[[1]]), lengths(t$chain[[1]])) &&
		identical(class(s$chain[[1]][[1]][[1]]), class(t$chain[[1]][[1]][[1]])) &&
		identical(names(attributes(s$chain[[1]][[1]][[1]])),
			names(attributes(t$chain[[1]][[1]][[1]])))
	cat(sprintf("returnDataFrame %s: iterations serial %d threads %d; same structure %s\n",
		df, length(s$chain), length(t$chain), sameShape))
	ok[[paste0("ml_chains_", df)]] <- sameShape
}

cat("\n===== 4. ML lrt =====\n")
## thermo is replaced by a check: the log likelihoods recorded in phase 3
## must be those of the stored chains (getLikelihoods at the phase 3 theta),
## and getLikelihoods in threads must equal the serial one
lrtCheck <- new.env()
origThermo <- RSiena:::thermo
assignInNamespace("thermo", function(z, x, subphase, ...)
{
	n <- length(z$myloglik)
	gl <- get("getLikelihoods", envir = asNamespace("RSiena"))
	a <- gl(z$theta, z, getScores = TRUE, iterSequence = n:1)
	zs <- z
	zs$mlThreads <- NULL
	b <- gl(z$theta, zs, getScores = TRUE, iterSequence = n:1)
	lrtCheck$n <- n
	lrtCheck$n3 <- x$n3
	lrtCheck$identical <- identical(a, b)
	lrtCheck$maxdiff <- max(abs(a$lik - z$myloglik))
	z
}, "RSiena")
for (nodes in c(1, 2))
{
	x <- algML(7, n3 = 100)
	x$lrt <- TRUE
	x$thermo <- TRUE
	t0 <- proc.time()[[3]]
	a <- est(x, dNet, eNet, nodes)
	cat(sprintf("nbrNodes %d: %.1fs, %d log likelihoods for n3 = %d, max|recorded - recomputed| %.2g, threaded getLikelihoods identical to serial %s\n",
		nodes, proc.time()[[3]] - t0, lrtCheck$n, lrtCheck$n3,
		lrtCheck$maxdiff, lrtCheck$identical))
	ok[[paste0("lrt_", nodes)]] <- lrtCheck$n == lrtCheck$n3 &&
		lrtCheck$maxdiff < 1e-6 && isTRUE(lrtCheck$identical)
}
assignInNamespace("thermo", origThermo, "RSiena")

cat("\n===== 5. ML phase2imp =====\n")
glCheck <- new.env()
glCheck$n <- 0L
glCheck$identical <- TRUE
origGL <- RSiena:::getLikelihoods
assignInNamespace("getLikelihoods", function(theta, z, getScores = FALSE,
	iterSequence)
{
	a <- origGL(theta, z, getScores, iterSequence)
	zs <- z
	zs$mlThreads <- NULL
	b <- origGL(theta, zs, getScores, iterSequence)
	glCheck$n <- glCheck$n + 1L
	glCheck$identical <- glCheck$identical && identical(a, b)
	a
}, "RSiena")
for (nodes in c(1, 2))
{
	x <- algML(9, n3 = 50)
	x$phase2imp <- TRUE
	a <- tryCatch(est(x, dNet, eNet, nodes), error = function(e) e)
	cat(sprintf("nbrNodes %d: %s\n", nodes, if (inherits(a, "error"))
		conditionMessage(a) else sprintf("theta %s; se %s",
			paste(round(a$theta, 3), collapse = " "),
			paste(round(a$se, 3), collapse = " "))))
	if (nodes == 2)
	{
		ok$phase2imp <- !inherits(a, "error")
	}
}
cat(sprintf("getLikelihoods calls %d, threaded identical to serial %s\n",
	glCheck$n, glCheck$identical))
ok$getLikelihoods <- glCheck$identical && glCheck$n > 0
assignInNamespace("getLikelihoods", origGL, "RSiena")

cat("\n===== 6. multi_siena storeScores =====\n")
scCheck <- new.env()
scCheck$n <- 0L
scCheck$identical <- TRUE
origBS <- RSiena:::bayesScores
assignInNamespace("bayesScores", function(z)
{
	a <- origBS(z)
	b <- RSiena:::getProbabilitiesFromC(z, getScores = TRUE)[[2]]
	scCheck$n <- scCheck$n + 1L
	scCheck$identical <- scCheck$identical && identical(a, b)
	a
}, "RSiena")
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
Sig <- diag(0.09, 4)
for (nodes in c(1, 2))
{
	zE <- quiet(multi_siena(data = multiData, effects = eff.p,
		## on these 5-actor groups the startup estimate exceeds thetaBound = 50
		## for many seeds (potential bug 26, also before Step 31); 123 and 7
		## work for 1 and 2 nodes. Only bayesScores itself is compared.
		control_algo = set_algorithm_saom(seed = if (nodes == 1) 123 else 7,
			prML = 2),
		control_mcmc = set_algorithm_mcmc(nprewarm = 2, nwarm = 5, nmain = 10,
			nrunMHBatches = 5, nImproveMH = 2, initgainGroupwise = 0),
		priorMu = Mu, priorSigma = Sig, priorKappa = 0.09,
		reductionFactor = 0.1, saveFreq = 0, storeScores = TRUE,
		nbrNodes = nodes))
	cat(sprintf("nbrNodes %d: ThinnedScores %s\n", nodes,
		paste(dim(zE$ThinnedScores), collapse = " x ")))
}
cat(sprintf("bayesScores calls %d, identical to getProbabilitiesFromC %s\n",
	scCheck$n, scCheck$identical))
ok$bayesScores <- scCheck$identical && scCheck$n > 0
assignInNamespace("bayesScores", origBS, "RSiena")

cat("\n")
print(unlist(ok))
cat(if (all(unlist(ok))) "ALL CHECKS OK\n" else "SOME CHECKS FAILED\n")
