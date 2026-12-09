## Check of the stacked call of the ML chains of all ADS members (Step 27,
## bayesChainStepsAll, member column of callGrid in C++): in a patched copy
## of multi_siena, at every MCMC iteration of the population, the log
## likelihoods of the stored chains of all members computed in one stacked
## call (C_bayesLoglik with a member column) must be identical to those
## computed member by member. This checks that every row takes the
## parameters, the stored chain and the basic rates (overrideBasicRate) of
## its own member.
## Usage: Rscript dev/verify/ads_stacked_check.R <lib> [nbrNodes]
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
nodes <- if (length(args) >= 2) as.integer(args[2]) else 1L
library(RSiena, lib.loc = lib)
ns <- asNamespace("RSiena")
old <- setwd(tempdir())
on.exit(setwd(old))

checkEnv <- new.env()
checkEnv$maxDiff <- 0
checkEnv$n <- 0
stackedLoglik <- function(zs, thetaMats)
{
	f <- get("FRANstore", ns)()
	K <- length(thetaMats)
	nr <- nrow(zs$callGrid)
	callGrid <- cbind(zs$callGrid[rep(seq_len(nr), K), 1:2, drop = FALSE],
		rep(seq_len(K), each = nr))
	storage.mode(callGrid) <- "integer"
	.Call(get("C_bayesLoglik", ns), PACKAGE = "RSiena", f$pData, f$pModel,
		f$myeffects, do.call(rbind, thetaMats), callGrid,
		get("bayesThreads", ns)(zs), c(0L, as.integer(K)))
}
memberLoglik <- function(zs, thetaMats)
{
	f <- get("FRANstore", ns)()
	K <- length(thetaMats)
	callGrid <- zs$callGrid
	storage.mode(callGrid) <- "integer"
	unlist(lapply(seq_len(K), function(k)
		.Call(get("C_bayesLoglik", ns), PACKAGE = "RSiena", f$pData,
			f$pModel, f$myeffects, thetaMats[[k]], callGrid,
			get("bayesThreads", ns)(zs), as.integer(c(k - 1, K)))))
}
checkHook <- function(zs, thetaMats)
{
	a <- stackedLoglik(zs, thetaMats)
	b <- memberLoglik(zs, thetaMats)
	checkEnv$maxDiff <- max(checkEnv$maxDiff, abs(a - b))
	checkEnv$n <- checkEnv$n + 1
	## members must differ (otherwise the check is weak)
	checkEnv$spread <- max(c(checkEnv$spread, diff(range(a))))
}

## patch: call checkHook just before and after the stacked chain steps
src <- deparse(get("multi_siena", ns), width.cutoff = 500L)
at <- grep("ansAll <- bayesChainStepsAll(zsmall,", src, fixed = TRUE)
stopifnot(length(at) == 1, grepl("thetaMat))$", src[at]))
hook <- paste0(".checkHook(zsmall, lapply(1:K, function(k) ",
	"adsState[[k]]$z$thetaMat))")
src <- c(src[1:(at - 1)], hook, src[at], hook, src[(at + 1):length(src)])
patched <- eval(parse(text = src), envir = ns)
environment(patched) <- ns
assign(".checkHook", checkHook, envir = globalenv())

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
eff <- setEffect(eff, egoX, interaction1 = "x", verbose = FALSE)
mcmc <- set_algorithm_mcmc(nprewarm = 5, nwarm = 6, nmain = 6,
	nrunMHBatches = 5, initgainGroupwise = 0, adsChains = 4)
out <- capture.output(z <- patched(data = multiData, effects = eff,
	control_algo = set_algorithm_saom(prML = 2, seed = 1),
	control_mcmc = mcmc, priorMu = c(3, -2, 2), priorSigma = diag(c(1, 0.25,
	0.25)), priorKappa = 0.1, reductionFactor = 0.1, saveFreq = 0,
	nbrNodes = nodes))
cat("comparisons:", checkEnv$n, " max |stacked - by member|:",
	checkEnv$maxDiff, " spread over members:", round(checkEnv$spread, 2),
	"\n")
cat(if (checkEnv$n > 0 && checkEnv$maxDiff == 0 && checkEnv$spread > 0)
	"OK\n" else "FAILED\n")
