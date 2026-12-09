## Reproduces the "Potential bugs" of dev/CHANGES_robert.md with the
## ORIGINAL package: RSiena 1.6.14 (base commit 2c36ea4) and, for bugs 9-14,
## multiSiena 1.2.40. Only functions of these versions are used.
##
## Usage: Rscript dev/verify/bugs_repro.R <RSiena 1.6.14 library> [<multiSiena library>]
## e.g.   Rscript dev/verify/bugs_repro.R dev/verify/lib_baseline dev/verify/lib_multi_baseline
##
## Method. RSiena:::getChangeContributions(data, effects) returns the
## contributions the simulation uses at the first observation:
## cc[[group]][[period]][[effect]][[ego]], for a network the vector over
## alters j (toggle i -> j), for a behavior c(down, stay, up). The change of
## the effect's statistic s_i is obtained
##   - for networks from the C++ actor statistics (getTargets with
##     returnActorStatistics, which are those of the second observation):
##     data sets whose second observation is the first one with and without
##     the tie i -> j;
##   - for behavior from the formula in the manual, which is first checked
##     against the C++ actor statistic of the second observation.
## The C++ statistic is then consistent with the formula, and the
## contribution should be its change.

args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
libMulti <- if (length(args) >= 2) normalizePath(args[2], winslash = "/") else NA
library(RSiena, lib.loc = lib)
cat("RSiena", as.character(packageVersion("RSiena", lib.loc = lib)), "\n")
old <- setwd(tempdir())
on.exit(setwd(old))
ok <- function(label, bug) cat(sprintf("%-58s %s\n", label,
	if (bug) "BUG REPRODUCED" else "not reproduced"))

## helpers --------------------------------------------------------------
contributions <- function(dat, eff)
{
	cc <- RSiena:::getChangeContributions(dat, eff)
	list(cc = cc[[1]][[1]], names = attr(cc, "effectNames"))
}
actorStats <- function(dat, eff)
{
	setup <- RSiena:::sienaSetupForCpp(dat, eff, includeBehavior = TRUE,
		includeBipartite = TRUE, returnActorStatistics = TRUE,
		returnStaticChangeContributions = FALSE, parallelrun = FALSE)
	a <- .Call(RSiena:::C_getTargets, PACKAGE = "RSiena", setup$pData,
		setup$pModel, setup$myeffects, parallelrun = FALSE,
		returnActorStatistics = TRUE, returnStaticChangeContributions = FALSE)
	s <- a[[1]][[2]] # statistics of the second observation, by effect
	names(s) <- attr(a, "effectNames")
	s
}
X1 <- s501
X2 <- s502
n <- 50
z1 <- s50a[, 1]
z2 <- s50a[, 2]

## Behavior effects (bugs 1-4): data with two observations ---------------
fr <- sienaDependent(array(c(X1, X2), dim = c(n, n, 2)))
drink <- sienaDependent(cbind(z1, z2), type = "behavior")
set.seed(3)
v <- coCovar(round(rnorm(n), 2))
datB <- sienaDataCreate(fr, drink, v)
zbar <- attr(datB$depvars$drink, "behMean") # mean over all observations
if (is.null(zbar)) zbar <- mean(c(z1, z2))
rng <- attr(datB$depvars$drink, "range")
simMean <- attr(datB$depvars$drink, "simMean")
vc <- attr(datB$cCovars$v, "mean")
vcent <- as.vector(datB$cCovars$v) - vc
cat("behavior mean", round(zbar, 4), "range", rng, "simMean", round(simMean, 4),
	"\n")
sim <- function(z) 1 - abs(outer(z, z, "-")) / rng
behEffect <- function(short, ...)
{
	e <- getEffects(datB)
	e <- do.call(includeEffects, list(e, as.name(short), name = "drink",
		..., verbose = FALSE))
	e
}
## the contribution vectors (down, stay, up) of one effect, all egos
behContr <- function(e, short)
{
	r <- contributions(datB, e)
	k <- which(r$names == short)
	t(sapply(r$cc[[k]], identity))
}
behStat <- function(e, short)
{
	actorStats(datB, e)[[short]]
}

### Bug 1: totSim. s_i = sum_j x_ij (sim_ij - simMean); simMean cancels in
### the change, but the contribution subtracts x_i+ * simMean.
e <- behEffect("totSim", interaction1 = "fr")
## (the C++ behavior statistic uses the network at the start of the period)
s2 <- rowSums(X1 * (sim(z2) - simMean) * (1 - diag(n)))
cat("bug 1: formula = C++ statistic:", isTRUE(all.equal(s2,
	behStat(e, "totSim"), check.attributes = FALSE)), "\n")
C <- behContr(e, "totSim")
zc <- z1
chg <- function(z, i, d) { z2 <- z; z2[i] <- z2[i] + d; z2 }
ego <- which(rowSums(X1) > 0 & z1 > 1 & z1 < 5)[1]
sUp <- sum(X1[ego, ] * (sim(chg(z1, ego, 1))[ego, ] - sim(z1)[ego, ]))
sDown <- sum(X1[ego, ] * (sim(chg(z1, ego, -1))[ego, ] - sim(z1)[ego, ]))
cat(sprintf("  ego %d: change of s_i  up %.4f down %.4f\n", ego, sUp, sDown))
cat(sprintf("  ego %d: contribution   up %.4f down %.4f; x_i+ * simMean = %.4f\n",
	ego, C[ego, 3], C[ego, 1], sum(X1[ego, ]) * simMean))
ok("1  totSim: contribution = change - x_i+ * simMean",
	abs(C[ego, 3] - (sUp - sum(X1[ego, ]) * simMean)) < 1e-6 &&
	abs(C[ego, 3] - sUp) > 1e-3)

### Bug 2: avSimPopAlt / totSimPopAlt. Equal alters are counted as higher.
### s_i (totSimPopAlt) = sum_j x_ij x_+j (sim_ij - simMean).
for (short in c("totSimPopAlt", "avSimPopAlt"))
{
	e <- behEffect(short, interaction1 = "fr")
	C <- behContr(e, short)
	ind1 <- colSums(X1)
	f <- function(z, i)
	{
		s <- sum(X1[i, ] * ind1 * (sim(z)[i, ] - simMean) * (seq_len(n) != i))
		if (short == "avSimPopAlt") s / max(1, sum(X1[i, ])) else s
	}
	## egos with an alter at the same value: the counts differ there
	egos <- which(sapply(1:n, function(i) any(X1[i, ] == 1 & z1 == z1[i])) &
		z1 > 1 & z1 < 5)
	d <- sapply(egos, function(i) C[i, 3] - (f(chg(z1, i, 1), i) - f(z1, i)))
	cat(sprintf("  %s: max |contribution - change|, egos with equal alters: %.4f\n",
		short, max(abs(d))))
	ok(paste0("2  ", short, ": contribution != change of s_i"),
		max(abs(d)) > 1e-3)
}

### Bug 3: avAltPop / totAltPop. s_i is linear in z_i, so the contribution
### for a down step must be minus that for an up step.
for (short in c("avAltPop", "totAltPop"))
{
	e <- behEffect(short, interaction1 = "fr")
	C <- behContr(e, short)
	egos <- which(rowSums(X1) > 0 & z1 > 1 & z1 < 5)
	r <- C[egos, 1] / C[egos, 3]
	cat(sprintf("  %s: contribution(down) / contribution(up), first egos: %s\n",
		short, paste(round(head(r, 5), 3), collapse = " ")))
	ok(paste0("3  ", short, ": contribution(down) != -contribution(up)"),
		any(abs(C[egos, 1] + C[egos, 3]) > 1e-6))
}

### Bug 4: avXAltDist2 family. s_i = z_i * (average over alters j of the
### average of v over j's alters other than i): linear in z_i, and the
### contribution per unit should not depend on ego's own behavior.
### The code subtracts ego's behavior instead of ego's covariate value.
e <- behEffect("avXAltDist2", interaction1 = "v", interaction2 = "fr")
C <- behContr(e, "avXAltDist2")
f4 <- function(X, i)
{
	alters <- which(X[i, ] == 1)
	if (length(alters) == 0) return(0)
	mean(sapply(alters, function(j) {
		h <- setdiff(which(X[j, ] == 1), i)
		if (length(h) == 0) 0 else mean(vcent[h])
	}))
}
egos <- which(rowSums(X1) > 0 & z1 > 1 & z1 < 5)
want <- sapply(egos, function(i) f4(X1, i))
d <- C[egos, 3] - want
cat(sprintf("  avXAltDist2: contribution(up) - formula, first egos: %s\n",
	paste(round(head(d, 5), 3), collapse = " ")))
ok("4  avXAltDist2: contribution != change of s_i", max(abs(d)) > 1e-3)

### Bug 15 (first, since bug 5 needs it): no settings model can be
### specified. describeTheSetting (R/sienaDataCreate.r) does
### rownames(dts) <- 1:seq_len(dtsn) with dtsn a character vector, and
### getEffects calls it for every variable with settings.
fr <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
dS <- RSiena:::createSettings(sienaDataCreate(fr), "fr")
r15 <- tryCatch(suppressWarnings(getEffects(dS)), error = function(e)
	conditionMessage(e))
cat("  getEffects on data with settings:", if (is.character(r15)) r15 else
	"works", "\n")
ok("15 getEffects fails for every settings model", is.character(r15))
## work around bug 15 for bug 5
f15 <- RSiena:::describeTheSetting
body(f15) <- parse(text = sub("1:seq_len(dtsn)", "seq_along(dtsn)",
	paste(deparse(body(f15)), collapse = "\n"), fixed = TRUE))[[1]]
assignInNamespace("describeTheSetting", f15, "RSiena")

### Bug 5: settingSizeActInv. SettingSizeEffect.cpp decides levalLog from
### the effect parameter (parm = 0 -> log) before it looks at linv; the
### allEffects row of settingSizeActInv has parm 0, so its statistic is
### log(size). And the inverse branch, if it were reached, computes
### 1/(size+1) in int arithmetic: 0 for every size >= 1.
eS <- getEffects(dS)
eInv <- setEffect(eS, settingSizeActInv, verbose = FALSE)
eSize <- setEffect(eS, settingSizeAct, verbose = FALSE)
sInv <- invisible(actorStats(dS, eInv)$settingSizeActInv)
size <- invisible(actorStats(dS, eSize)$settingSizeAct)
cat(sprintf("  setting sizes %s\n  settingSizeActInv %s\n  1/(size+1) would be %s\n",
	paste(head(size, 6), collapse = " "), paste(round(head(sInv, 6), 3),
	collapse = " "), paste(round(head(1 / (size + 1), 6), 3), collapse = " ")))
ok("5  settingSizeActInv computes log(size), not 1/(size+1)",
	isTRUE(all.equal(sInv, ifelse(size > 0, log(size), 0))))

## Network effects (bug 6, 7): change of the C++ statistic -----------
netCheck <- function(short, ..., nTies = 40, cov = NULL)
{
	mk <- function(Xb)
	{
		f <- sienaDependent(array(c(X1, Xb), dim = c(n, n, 2)),
			allowOnly = FALSE)
		if (is.null(cov)) sienaDataCreate(f) else sienaDataCreate(f, v)
	}
	d0 <- mk(X1)
	e <- getEffects(d0)
	e <- do.call(includeEffects, list(e, as.name(short), ..., verbose = FALSE))
	k <- short
	cc <- contributions(d0, e)
	kc <- which(cc$names == short)
	s0 <- actorStats(d0, e)[[k]]
	set.seed(11)
	res <- NULL
	for (t in 1:nTies)
	{
		i <- sample(n, 1); j <- sample(setdiff(1:n, i), 1)
		Xb <- X1; Xb[i, j] <- 1 - Xb[i, j]
		s1 <- suppressWarnings(actorStats(mk(Xb), e)[[k]])
		dS <- s1[i] - s0[i] # change of s_i by the toggle (as the contribution)
		res <- rbind(res, c(i = i, j = j, tie = X1[i, j],
			contribution = cc$cc[[kc]][[i]][j], change = dS))
	}
	res
}
for (spec in list(list("density"), list("transTrip"), list("inPop")))
{
	r <- do.call(netCheck, spec)
	cat(sprintf("  control %s: %d of %d toggles differ\n", spec[[1]],
		sum(abs(r[, "contribution"] - r[, "change"]) > 1e-6), nrow(r)))
}
for (spec in list(list("inPopX", interaction1 = "v", cov = TRUE),
	list("outActX", interaction1 = "v", cov = TRUE),
	list("reciPop")))
{
	short <- spec[[1]]
	r <- do.call(netCheck, spec)
	bad <- abs(r[, "contribution"] - r[, "change"]) > 1e-6
	cat(sprintf("  %s: %d of %d toggles differ (absent ties %d, present %d)\n",
		short, sum(bad), nrow(r), sum(bad & r[, "tie"] == 0),
		sum(bad & r[, "tie"] == 1)))
	ok(paste0("6  ", short, ": contribution != change of s_i"), any(bad))
}
## (only toggles where i -> j is another leg of a configuration show it)
for (spec in list(list("simXTransTrip", interaction1 = "v", cov = TRUE,
		nTies = 150)))
{
	short <- spec[[1]]
	r <- do.call(netCheck, spec)
	bad <- abs(r[, "contribution"] - r[, "change"]) > 1e-6
	cat(sprintf("  %s: %d of %d toggles differ\n", short, sum(bad), nrow(r)))
	ok(paste0("7  ", short, ": contribution = part of the change"), any(bad))
}

### Bug 16 (and 8): quad_cc. s_i = (z_i - mean of the current z)^2.
### QuadraticShapeCcEffect::calculateChangeContribution returns
### (2 * value(actor) - currentMean + d) * d instead of
### (2 * (value(actor) - currentMean) + d) * d: off by d * currentMean
### (value() is the raw behavior). Besides (bug 8), the contemporaneous mean
### itself changes with z_i, an error of order 1/n.
e <- behEffect("quad_cc")
s2 <- (z2 - mean(z2))^2
cat("bug 16: formula = C++ statistic:", isTRUE(all.equal(s2,
	behStat(e, "quad_cc"), check.attributes = FALSE)), "\n")
C <- behContr(e, "quad_cc")
f8 <- function(z, i) (z[i] - mean(z))^2
egos <- which(z1 > 1 & z1 < 5)
d <- sapply(egos, function(i) C[i, 3] - (f8(chg(z1, i, 1), i) - f8(z1, i)))
cat(sprintf("  quad_cc: max |contribution - change| %.4f (1/n = %.3f)\n",
	max(abs(d)), 1 / n))
cat(sprintf("  contribution - change = mean(z) = %.3f (up to order 1/n): %s\n",
	mean(z1), paste(round(head(d, 4), 3), collapse = " ")))
ok("16 quad_cc: contribution off by d * mean(z)",
	all(abs(d - mean(z1)) < 0.15))

## Bug 5a: ML with returnDeps = TRUE: the rate scores are 0 -------------
net3 <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
dat3 <- sienaDataCreate(net3)
eff3 <- includeEffects(getEffects(dat3), transTrip, verbose = FALSE)
sfRate <- function(returnDeps)
{
	alg <- sienaAlgorithmCreate(maxlike = TRUE, n3 = 100, nsub = 1,
		seed = 77, projname = NULL)
	invisible(capture.output(a <- siena07(alg, data = dat3, effects = eff3,
		batch = TRUE, silent = TRUE, returnDeps = returnDeps)))
	list(sd = apply(a$sf[, 1:2], 2, sd), theta = a$theta)
}
fF <- sfRate(FALSE)
fT <- sfRate(TRUE)
cat(sprintf("  sd of phase 3 rate scores: returnDeps=FALSE %s; TRUE %s\n",
	paste(round(fF$sd, 3), collapse = " "), paste(round(fT$sd, 3),
	collapse = " ")))
cat(sprintf("  max |theta(TRUE) - theta(FALSE)| = %.3f\n",
	max(abs(fT$theta - fF$theta))))
ok("5a ML returnDeps=TRUE: rate scores are all 0", all(fT$sd == 0))

## multiSiena 1.2.40 (bugs 9-14) --------------------------------------
if (!is.na(libMulti))
{
	.libPaths(c(libMulti, lib, .libPaths()))
	## for the PSOCK workers of bug 9
	Sys.setenv(R_LIBS = paste(c(libMulti, lib), collapse = .Platform$path.sep))
	library(multiSiena, lib.loc = libMulti)
	cat("multiSiena", as.character(packageVersion("multiSiena",
		lib.loc = libMulti)), "\n")
	mData <- list()
	for (i in 1:10)
	{
		net <- as_dependent_rsiena(array(c(smallNetworks[[1]],
			smallNetworks[[4 * i + 1]]), dim = c(5, 5, 2)), allowOnly = FALSE)
		mData[[i]] <- make_data_rsiena(net)
	}
	multiData <- make_group_rsiena(mData)
	effM <- make_specification(multiData)
	effM <- set_effect(effM, density, random = TRUE, verbose = FALSE)
	effM <- set_effect(effM, recip, random = TRUE, verbose = FALSE)
	effM <- set_effect(effM, transTrip, random = TRUE, verbose = FALSE)
	Mu <- c(1, -1, 0.5, 0.2)
	Sig <- diag(0.09, 4)
	mcmc <- set_algorithm_mcmc(nprewarm = 2, nwarm = 5, nmain = 10,
		nrunMHBatches = 5, nImproveMH = 2, initgainGroupwise = 0)
	runM <- function(..., control_mcmc = mcmc)
	{
		v <- NULL
		err <- tryCatch({
			invisible(capture.output(v <- multi_siena(data = multiData,
				effects = effM, control_algo = set_algorithm_saom(seed = 123,
				prML = 2), control_mcmc = control_mcmc, priorMu = Mu,
				priorSigma = Sig, priorKappa = 0.09, reductionFactor = 0.1,
				saveFreq = 0, silentstart = TRUE, ...)))
			NULL
		}, error = function(e) conditionMessage(e))
		list(value = v, error = err)
	}
	if (exists("acceptsEta", globalenv())) rm("acceptsEta", envir = globalenv())
	if (exists("nwarm", globalenv())) rm("nwarm", envir = globalenv())

	### 12: chains run with the thetaMat of the start of the MCMC cycle.
	nsM <- asNamespace("multiSiena")
	assign(".rec12", new.env(), globalenv())
	.rec12$stale <- 0; .rec12$calls <- 0
	## maxlikec is called as z$FRAN(zsmall, ...) in MCMCcycle; compare the
	## thetaMat it gets with the current z$thetaMat of multi_siena
	## (found from the caller's frame).
	trace("maxlikec", where = nsM, print = FALSE, tracer = quote({
		zz <- NULL
		for (fr in rev(sys.frames()))
			if (exists("MCMCcycle", envir = fr, inherits = FALSE) &&
				exists("z", envir = fr, inherits = FALSE))
			{
				zz <- get("z", envir = fr)
				break
			}
		if (!is.null(z$thetaMat) && !is.null(zz) && !identical(zz, z))
		{
			if (!is.null(zz$thetaMat))
			{
				.rec12$calls <- .rec12$calls + 1
				if (!identical(zz$thetaMat, z$thetaMat))
					.rec12$stale <- .rec12$stale + 1
			}
		}
	}))
	A <- runM()
	untrace("maxlikec", where = nsM)
	cat(sprintf("  chain MH steps: %d of %d used a thetaMat other than the current one\n",
		.rec12$stale, .rec12$calls))
	ok("12 chains use the thetaMat of the start of the cycle",
		.rec12$stale > 0)
	### 14 (partly): acceptsEta is left in the global environment.
	ok("14 acceptsEta assigned into the global environment",
		exists("acceptsEta", globalenv()))
	cat("14 browser() calls in multi_siena:",
		sum(grepl("^\\s*browser\\(\\)", deparse(multiSiena::multi_siena))),
		"\n")

	### 9: nbrNodes = 2 (the model of ?multi_siena: 8 groups, egoX fixed).
	### maxlikec (multiSiena R/maxlikec.r:80) runs the groups and periods with
	### parRapply, which concatenates the per-row result lists into one list;
	### lapply(anss, "[[", 7) then fails (line 101). getProbabilitiesFromC
	### (line 273) has the same pattern.
	mDataB <- list()
	for (i in 1:8)
	{
		net <- as_dependent_rsiena(array(c(smallNetworks[[1]],
			smallNetworks[[i + 1]]), dim = c(5, 5, 2)), allowOnly = FALSE)
		num <- as_covariate_rsiena(rep(i, 5), warn = FALSE)
		mDataB[[i]] <- make_data_rsiena(net, num)
	}
	multiDataB <- make_group_rsiena(mDataB)
	effB <- make_specification(multiDataB)
	effB <- set_effect(effB, density, random = TRUE, verbose = FALSE)
	effB <- set_effect(effB, recip, random = TRUE, verbose = FALSE)
	effB <- set_effect(effB, transTrip, random = TRUE, verbose = FALSE)
	effB <- set_effect(effB, egoX, covar1 = "num", verbose = FALSE)
	in9 <- FALSE
	r9 <- tryCatch(withCallingHandlers({
		invisible(capture.output(multi_siena(data = multiDataB, effects = effB,
			control_algo = set_algorithm_saom(prML = 2, seed = 531),
			control_mcmc = set_algorithm_mcmc(nprewarm = 5, nwarm = 10,
				nmain = 30, nrunMHBatches = 10, nImproveMH = 20,
				initgainGroupwise = 0), priorMu = Mu, priorSigma = Sig,
			priorKappa = 0.09, reductionFactor = 0.1, saveFreq = 0,
			nbrNodes = 2)))
		NULL
	}, error = function(e) in9 <<- any(grepl("z$FRAN(zsmall",
		vapply(sys.calls(), function(cl) deparse(cl)[1], ""), fixed = TRUE))),
	error = function(e) paste0(conditionMessage(e), " in ",
		paste(deparse(conditionCall(e))[1], collapse = "")))
	cat("  error:", r9, "\n")
	cat("  in z$FRAN (maxlikec, parRapply branch) called from MCMCcycle:", in9, "\n")
	ok("9  nbrNodes = 2 stops with an error in maxlikec",
		!is.null(r9) && in9)
	### 10: prevBayes.
	r10 <- runM(prevBayes = A$value)
	cat("  error:", r10$error, "\n")
	ok("10 prevBayes stops with an error",
		!is.null(r10$error) && grepl("endPhase1", r10$error))
	### 11: storeAll.
	r11 <- runM(storeAll = TRUE)
	cat("  error:", r11$error, "\n")
	ok("11 storeAll = TRUE stops with an error", !is.null(r11$error))
	### 13: nwarm < 5 is meant to be raised to 5, but nwarm <<- 5 assigns in
	### the global environment.
	r13 <- runM(control_mcmc = set_algorithm_mcmc(nprewarm = 2, nwarm = 2,
		nmain = 10, nrunMHBatches = 5, nImproveMH = 2, initgainGroupwise = 0))
	cat(sprintf("  nwarm requested 2: global nwarm = %s, result nwarm = %s%s\n",
		if (exists("nwarm", globalenv())) get("nwarm", globalenv()) else "-",
		if (is.null(r13$value)) "-" else r13$value$nwarm,
		if (is.null(r13$error)) "" else paste(", error:", r13$error)))
	ok("13 nwarm <<- 5 lands in the global environment",
		exists("nwarm", globalenv()))
}
