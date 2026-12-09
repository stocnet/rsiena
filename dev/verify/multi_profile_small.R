args <- commandArgs(trailingOnly = TRUE)
library(RSiena, lib.loc = args[1])
setwd(tempdir())
set.seed(42)
w <- list(s501, s502, s503); mData <- list(); g <- 0
for (half in list(1:25, 26:50)) for (pr in list(c(1, 2), c(2, 3), c(1, 3)))
{
	g <- g + 1
	nn <- sienaDependent(array(c(w[[pr[1]]][half, half], w[[pr[2]]][half, half]),
		dim = c(25, 25, 2)))
	mData[[g]] <- sienaDataCreate(nn, x = coCovar(round(rnorm(25, g / 3), 2)))
}
gd <- sienaGroupCreate(mData)
e3 <- getEffects(gd)
e3 <- setEffect(e3, density, random = TRUE, verbose = FALSE)
e3 <- setEffect(e3, recip, random = TRUE, verbose = FALSE)
e3 <- setEffect(e3, egoX, interaction1 = "x", verbose = FALSE)
pf <- args[2]
Rprof(pf, interval = 0.002, line.profiling = TRUE)
t0 <- proc.time()
invisible(capture.output(z <- multi_siena(data = gd, effects = e3,
	control_algo = set_algorithm_saom(prML = 2, seed = 2026),
	control_mcmc = set_algorithm_mcmc(nprewarm = 3, nwarm = 5, nmain = 40,
		initgainGroupwise = 0), priorMu = c(3, -2, 2), priorSigma =
	diag(c(1, 0.25, 0.25)), priorKappa = 0.1, reductionFactor = 0.1,
	saveFreq = 0)))
Rprof(NULL)
print(proc.time() - t0)
s <- summaryRprof(pf, lines = "both")
print(head(s$by.self, 25))
s2 <- summaryRprof(pf)
print(head(s2$by.total, 45))
