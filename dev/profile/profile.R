## Sample the C++ code of RSiena while it runs a workload (Windows x64).
## Usage: Rscript dev/profile/profile.R <profile-lib> <workload> <out.txt>
##   workload: MoM (s50, 3 waves), ML (s50), multi (multi_siena, 6 groups of
##   25 actors), beh (network and behaviour), large (n = 300,
##   dev/verify/bench_large.R)
## Then: Rscript dev/profile/analyze.R <out.txt> <profile-lib>/RSiena/libs/x64/RSiena.dll
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
what <- args[2]
profileOut <- normalizePath(args[3], winslash = "/", mustWork = FALSE)
here <- normalizePath("dev/profile", winslash = "/")
repo <- normalizePath(".", winslash = "/")
library(RSiena, lib.loc = lib)
old <- setwd(tempdir())
dyn.load(file.path(here, "sampler.dll"))
start <- function() invisible(.C("sampler_start", 1L))
stop_ <- function() invisible(.C("sampler_stop", profileOut))

net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
t0 <- proc.time()
if (what == "MoM")
{
	d <- sienaDataCreate(net)
	eff <- includeEffects(getEffects(d), transTrip, cycle3, inPop)
	alg <- sienaAlgorithmCreate(nsub = 4, n3 = 3000, seed = 1, projname = NULL)
	start()
	z <- siena07(alg, data = d, effects = eff, batch = TRUE, silent = TRUE)
	stop_()
} else if (what == "ML") {
	d <- sienaDataCreate(net)
	eff <- includeEffects(getEffects(d), transTrip, cycle3, inPop)
	alg <- sienaAlgorithmCreate(maxlike = TRUE, nsub = 2, n3 = 200, seed = 1,
		projname = NULL)
	start()
	z <- siena07(alg, data = d, effects = eff, batch = TRUE, silent = TRUE)
	stop_()
} else if (what == "beh") {
	drink <- sienaDependent(s50a, type = "behavior")
	d <- sienaDataCreate(net, drink)
	eff <- includeEffects(getEffects(d), transTrip)
	eff <- includeEffects(eff, avAlt, name = "drink", interaction1 = "net")
	alg <- sienaAlgorithmCreate(nsub = 4, n3 = 3000, seed = 2, projname = NULL)
	start()
	z <- siena07(alg, data = d, effects = eff, batch = TRUE, silent = TRUE)
	stop_()
} else if (what == "multi") {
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
	e3 <- getEffects(gd)
	e3 <- setEffect(e3, density, random = TRUE, verbose = FALSE)
	e3 <- setEffect(e3, recip, random = TRUE, verbose = FALSE)
	e3 <- setEffect(e3, transTrip, verbose = FALSE)
	e3 <- setEffect(e3, egoX, interaction1 = "x", verbose = FALSE)
	start()
	invisible(capture.output(z <- multi_siena(data = gd, effects = e3,
		control_algo = set_algorithm_saom(prML = 2, seed = 2026),
		control_mcmc = set_algorithm_mcmc(nprewarm = 5, nwarm = 10, nmain = 60,
			initgainGroupwise = 0), priorMu = c(3, -2, 2),
		priorSigma = diag(c(1, 0.25, 0.25)), priorKappa = 0.1,
		reductionFactor = 0.1, saveFreq = 0)))
	stop_()
} else if (what == "large") {
	## bench_large.R reads its arguments with commandArgs(trailingOnly = TRUE)
	commandArgs <- function(trailingOnly = FALSE) c(lib, "200")
	start()
	sys.source(file.path(repo, "dev/verify/bench_large.R"), envir = environment())
	stop_()
} else {
	stop("unknown workload ", what)
}
setwd(old)
print(proc.time() - t0)
