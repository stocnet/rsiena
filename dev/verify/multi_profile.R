## Profile of multi_siena on a medium model: 6 groups of 50 actors (the s50
## network, waves 1 -> 2 and 2 -> 3, each group with its own covariate),
## random density, reciprocity, transitive triplets; fixed egoX.
## Usage: Rscript dev/verify/multi_profile.R <lib> [<out.rds>] [nbrNodes] [nmain]
##   with <out.rds>: no profile, saves the results (for comparisons).
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
out <- if (length(args) >= 2 && args[2] != "-") args[2] else NA
nodes <- if (length(args) >= 3) as.integer(args[3]) else 1L
nmain <- if (length(args) >= 4) as.integer(args[4]) else 10L
library(RSiena, lib.loc = lib)
old <- setwd(tempdir())
on.exit(setwd(old))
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
mcmc <- set_algorithm_mcmc(nprewarm = 3, nwarm = 5, nmain = nmain,
	nrunMHBatches = 10, nImproveMH = 10, initgainGroupwise = 0)
prof <- is.na(out)
if (prof) Rprof(file.path(tempdir(), "multi.prof"), interval = 0.005,
	line.profiling = FALSE)
t0 <- proc.time()[["elapsed"]]
invisible(capture.output(z <- multi_siena(data = multiData, effects = eff,
	control_algo = set_algorithm_saom(prML = 2, seed = 5),
	control_mcmc = mcmc, priorMu = Mu, priorSigma = Sig, priorKappa = 0.1,
	reductionFactor = 0.1, saveFreq = 0, nbrNodes = nodes)))
el <- proc.time()[["elapsed"]] - t0
cat(sprintf("elapsed %.1f s (nbrNodes %d, nmain %d)\n", el, nodes, nmain))
if (prof)
{
	Rprof(NULL)
	s <- summaryRprof(file.path(tempdir(), "multi.prof"))
	print(head(s$by.self, 15))
	print(head(s$by.total, 40))
} else {
	saveRDS(list(elapsed = el, z = z[c("ThinParameters", "ThinPosteriorMu",
		"ThinPosteriorEta", "ThinPosteriorSigma", "ThinBayesAcceptances",
		"theta", "thetaMat", "scaleFactors", "scaleFactorEta")]), out)
}
