## Checks of adaptive direction sampling (ADS) in multi_siena: the results
## of all chains stacked, print and summary, and continuation with prevBayes:
##   1  ADS (K = 4)               -> prevBayes with ADS (K = 4): the chains
##                                    continue from their final states
##   2  usual (adsChains = 1)     -> prevBayes with ADS (K = 4): new chains
##                                    drawn with the posterior covariance
##   3  ADS (K = 4)               -> prevBayes without ADS
## Model S of ads_rhat.R (6 groups of 25 actors).
## Usage: Rscript dev/verify/ads_prevbayes.R <lib> [nbrNodes]
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
nodes <- if (length(args) >= 2) as.integer(args[2]) else 1L
library(RSiena, lib.loc = lib)
old <- setwd(tempdir())
on.exit(setwd(old))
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
nWarmArg <- 10
nMainArg <- 30
run <- function(adsChains, prev = NULL, seed = 1)
{
	mcmc <- set_algorithm_mcmc(nprewarm = 5, nwarm = nWarmArg,
		nmain = nMainArg, nrunMHBatches = 10, nImproveMH = 20,
		initgainGroupwise = 0, adsChains = adsChains)
	t0 <- proc.time()[["elapsed"]]
	out <- capture.output(z <- multi_siena(data = multiData, effects = eff,
		control_algo = set_algorithm_saom(prML = 2, seed = seed),
		control_mcmc = mcmc, priorMu = c(3, -2, 2, 0.3),
		priorSigma = diag(c(1, 0.25, 0.25, 0.1)), priorKappa = 0.1,
		reductionFactor = 0.1, saveFreq = 0, nbrNodes = nodes,
		prevBayes = prev))
	z$elapsed <- proc.time()[["elapsed"]] - t0
	z
}
ok <- TRUE
check <- function(label, cond)
{
	cat(sprintf("%-62s %s\n", label, if (cond) "OK" else "FAILED"))
	if (!cond) ok <<- FALSE
}
## stacked results: main rows of chain k are those of adsThinParameters[, , , k]
checkStacked <- function(label, z, K, nwarm, nmain)
{
	check(paste(label, "nmain = K * nmain"), z$nmain == K * nmain)
	check(paste(label, "rows of ThinParameters"),
		dim(z$ThinParameters)[1] == nwarm + K * nmain)
	same <- all(sapply(1:K, function(k)
		identical(z$ThinParameters[nwarm + (k - 1) * nmain + 1:nmain, , ],
			z$adsThinParameters[nwarm + 1:nmain, , , k]) &&
		identical(z$ThinPosteriorMu[nwarm + (k - 1) * nmain + 1:nmain, ],
			z$adsThinPosteriorMu[nwarm + 1:nmain, , k])))
	check(paste(label, "main rows = those of each chain"), same)
	pm <- colMeans(z$ThinPosteriorMu[nwarm + 1:(K * nmain), ])
	pmK <- rowMeans(sapply(1:K, function(k)
		colMeans(z$adsThinPosteriorMu[nwarm + 1:nmain, , k])))
	check(paste(label, "posterior mean = mean over chains"),
		isTRUE(all.equal(pm, pmK)))
	p <- tryCatch(capture.output(print(z)), error = function(e) NULL)
	check(paste(label, "print works"), !is.null(p))
	s <- tryCatch(capture.output(print(summary(z))), error = function(e) NULL)
	check(paste(label, "summary works and mentions the chains"),
		any(grepl("Adaptive direction sampling with", s)))
}

zA <- run(4)
checkStacked("ADS:", zA, 4, nWarmArg, nMainArg)
check("ADS: final states of the 4 chains kept", length(zA$adsFinalStates) == 4)

## 1 ADS -> ADS: chains continue where they ended
z1 <- run(4, prev = zA, seed = 2)
check("1 ADS->ADS: starts = final states of prevBayes",
	all(sapply(1:4, function(k) identical(z1$adsStartThetaMat[[k]],
		zA$adsFinalStates[[k]]$thetaMat))))
check("1 ADS->ADS: gamma factors of prevBayes",
	identical(z1$adsGammaFactor, zA$adsGammaFactor))
checkStacked("1 ADS->ADS:", z1, 4, 0, nMainArg)

## 2 usual -> ADS: new chains from the posterior covariance
zU <- run(1)
z2 <- run(4, prev = zU, seed = 3)
checkStacked("2 usual->ADS:", z2, 4, 0, nMainArg)
r <- (zU$nwarm + 1):(zU$nwarm + zU$nmain)
postSd <- apply(zU$ThinParameters[r, , , drop = FALSE], c(2, 3), sd)
dist <- sapply(2:4, function(k)
{
	d <- sapply(1:zU$nGroup, function(i)
	{
		a <- z2$adsStartThetaMat[[k]][i, ]
		b <- z2$adsStartThetaMat[[1]][i, ]
		abs(a[!is.na(a)] - b[!is.na(b)]) / postSd[i, ]
	})
	median(d[is.finite(d) & d > 0])
})
cat("  2: median start distance from chain 1 / posterior sd:",
	round(dist, 2), "\n")
check("2 usual->ADS: starts about 1 posterior sd apart",
	all(dist > 0.2 & dist < 2))
check("2 usual->ADS: gamma adapted", !identical(z2$adsGammaFactor, c(1, 1)))

## 3 ADS -> usual
z3 <- run(1, prev = zA, seed = 4)
check("3 ADS->usual: no results of the earlier population",
	!any(grepl("^adsThin|^adsFinal|^adsStart|^adsAccept", names(z3))))
check("3 ADS->usual: nmain", z3$nmain == nMainArg)
p <- tryCatch(capture.output(print(z3)), error = function(e) NULL)
check("3 ADS->usual: print works", !is.null(p))

cat("posterior means of mu (ADS, 1, 2, 3, usual):\n")
pmu <- function(z) colMeans(z$ThinPosteriorMu[(z$nwarm + 1):(z$nwarm +
	z$nmain), , drop = FALSE])
print(round(rbind(ADS = pmu(zA), `1` = pmu(z1), `2` = pmu(z2), `3` = pmu(z3),
	usual = pmu(zU)), 3))
cat("elapsed:", round(sapply(list(zA, z1, zU, z2, z3), `[[`, "elapsed")), "s\n")
cat(if (ok) "ALL OK\n" else "SOME CHECKS FAILED\n")
