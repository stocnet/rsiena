## Runs the ?siena07 (man/siena.Rd) examples plus a few extra models
## (with nsub = 4, n3 = 1000 (ML s50: 500), n2start = 100: longer than the help
## page, so that results that differ only by random numbers agree closely) that
## exercise behaviour, ML-derivative and multi-process code paths, and saves
## the numerical results for later comparison.
##
## Usage:
##   Rscript dev/verify/run_examples.R <library path> <output .rds> [runs]
## e.g.
##   Rscript dev/verify/run_examples.R dev/verify/lib_baseline dev/verify/baseline.rds

args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
out <- normalizePath(args[2], winslash = "/", mustWork = FALSE)
only <- if (length(args) >= 3) strsplit(args[3], ",")[[1]] else NULL

## cluster workers (x8, x9) are new R processes: make them load the same
## RSiena build (they inherit R_LIBS), not the one in the default library
Sys.setenv(R_LIBS = paste(c(lib, Sys.getenv("R_LIBS")), collapse = ";"))
.libPaths(c(lib, .libPaths()))
library(RSiena, lib.loc = lib)
cat("RSiena loaded from:", find.package("RSiena"), "\n")
stopifnot(normalizePath(dirname(find.package("RSiena")), winslash = "/") == lib)

## RSIENA_NODETHREADS=false: nbrNodes uses PSOCK processes (as the baseline)
if (nzchar(Sys.getenv("RSIENA_NODETHREADS")))
{
	options(RSiena.nodeThreads = as.logical(Sys.getenv("RSIENA_NODETHREADS")))
}
## RSIENA_NODESCALING=legacy: phase 2 scaling for nbrNodes as before Step 10
if (Sys.getenv("RSIENA_NODESCALING") == "legacy")
{
	options(RSiena.nodeScaling = "legacy")
}
## RSIENA_THREADS=k: options(RSiena.threads = k) (1: serial simulation, as
## the baseline; unset: the default of the build under test)
if (nzchar(Sys.getenv("RSIENA_THREADS")))
{
	options(RSiena.threads = as.integer(Sys.getenv("RSIENA_THREADS")))
}
cat("RSiena.nodeThreads:", getOption("RSiena.nodeThreads", TRUE),
	" RSiena.nodeScaling:", getOption("RSiena.nodeScaling", "default"),
	" RSiena.threads:", format(getOption("RSiena.threads", "default")), "\n")

old <- setwd(tempdir())  # siena writes .txt output files
on.exit(setwd(old))

keep <- function(ans) {
	fields <- c("theta", "se", "covtheta", "tconv", "tconv.max", "targets",
		"sf", "sf2", "dfra", "dinv", "msf", "sd", "rate", "vrate", "n1",
		"n3", "Phase3nits", "OK", "termination", "sims", "ssc", "regrCoef",
		"regrCor", "estMeans", "sdf", "sdf2", "dfrac")
	res <- ans[intersect(fields, names(ans))]
	res
}

runs <- list()
timeit <- function(name, expr) {
	if (!is.null(only) && !(name %in% only)) return(invisible(NULL))
	cat("\n=========== run:", name, "===========\n")
	t0 <- proc.time()[["elapsed"]]
	ans <- eval.parent(substitute(expr))
	el <- proc.time()[["elapsed"]] - t0
	r <- keep(ans)
	r$elapsed <- el
	runs[[name]] <<- r
	cat(name, ": elapsed", round(el, 2), "s; theta =",
		paste(round(ans$theta, 4), collapse = " "), "\n")
	invisible(ans)
}

## ---- Examples from ?siena07 ------------------------------------------
mynet1 <- as_dependent_rsiena(array(c(tmp3, tmp4), dim = c(32, 32, 2)))
mydata <- make_data_rsiena(mynet1)
myeff <- make_specification(mydata)

myalgo <- set_algorithm_saom(nsub = 4, n3 = 1000, n2start = 100, seed = 1293)
timeit("ex1_siena_cond",
	siena(mydata, effects = myeff, control_algo = myalgo, batch = TRUE,
		silent = TRUE))

myalgorithm <- sienaAlgorithmCreate(nsub = 4, n3 = 1000, n2start = 100, seed = 1293,
	projname = NULL)
timeit("ex2_siena07_cond",
	siena07(myalgorithm, data = mydata, effects = myeff, batch = TRUE,
		silent = TRUE))

myalgo <- set_algorithm_saom(nsub = 4, n3 = 1000, n2start = 100, cond = FALSE,
	seed = 1273)
timeit("ex3_siena_uncond",
	siena(mydata, effects = myeff, control_algo = myalgo, batch = TRUE,
		silent = TRUE))

## continuous behaviour (the help example passes myalgo, as here)
set.seed(123)
y1 <- rnorm(50, 0, 3)
y2 <- exp(-0.1) * y1 + (1 - exp(-0.1)) * 1 / -0.1 +
	rnorm(50, 0, (exp(-0.2) - 1) / -0.2 * 1^2)
friend <- as_dependent_rsiena(array(c(s501, s502), dim = c(50, 50, 2)))
behavior <- as_dependent_rsiena(matrix(c(y1, y2), 50, 2), type = "continuous")
cdata <- make_data_rsiena(friend, behavior)
ceff <- make_specification(cdata, onePeriodSde = TRUE)
timeit("ex4_continuous",
	siena(cdata, effects = ceff, control_algo = myalgo, batch = TRUE,
		silent = TRUE))

## ML with missing data
mat1 <- matrix(c(0,0,1,1, 1,0,0,0, 0,0,0,1, 0,1,0,0), 4, 4, byrow = TRUE)
mat2 <- matrix(c(0,1,1,1, 1,0,0,0, 0,0,0,1, 0,0,1,0), 4, 4, byrow = TRUE)
mat3 <- matrix(c(0,1,0,1, 1,0,0,0, 0,0,0,0, NA,1,1,0), 4, 4, byrow = TRUE)
net <- as_dependent_rsiena(array(c(mat1, mat2, mat3), dim = c(4, 4, 3)),
	allowOnly = FALSE)
sdat <- make_data_rsiena(net)
alg <- set_algorithm_saom(maxlike = TRUE, nsub = 4, n3 = 1000, n2start = 100,
	seed = 12534)
effs <- make_specification(sdat)
timeit("ex5_ML_missing",
	siena(sdat, effects = effs, control_algo = alg, batch = TRUE,
		returnDeps = TRUE, silent = TRUE))

## ---- Extra coverage ---------------------------------------------------
## s50: network + behaviour, selection + influence, 3 waves
fr <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
drink <- sienaDependent(s50a, type = "behavior")
smoke <- coCovar(s50s[, 1])
sdata <- sienaDataCreate(fr, drink, smoke)
seff <- getEffects(sdata)
seff <- includeEffects(seff, transTrip, cycle3, inPop)
seff <- includeEffects(seff, egoX, altX, simX, interaction1 = "drink")
seff <- includeEffects(seff, simX, interaction1 = "smoke")
seff <- includeEffects(seff, avAlt, name = "drink", interaction1 = "fr")
salg <- sienaAlgorithmCreate(nsub = 4, n3 = 1000, n2start = 100, seed = 4321,
	projname = NULL)
timeit("x6_s50_beh",
	siena07(salg, data = sdata, effects = seff, batch = TRUE, silent = TRUE))

## s50 ML (exercises derivatives in ML code)
fr2 <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
mdata <- sienaDataCreate(fr2)
meff <- getEffects(mdata)
meff <- includeEffects(meff, transTrip)
malg <- sienaAlgorithmCreate(maxlike = TRUE, nsub = 4, n3 = 500, n2start = 100,
	seed = 777, projname = NULL)
timeit("x7_s50_ML",
	siena07(malg, data = mdata, effects = meff, batch = TRUE, silent = TRUE))

## multi-process run (PSOCK, 2 nodes), 3 waves so periods >= nodes
palg <- sienaAlgorithmCreate(nsub = 4, n3 = 1000, n2start = 100, seed = 2468,
	projname = NULL)
peff <- getEffects(sdata)
timeit("x8_parallel2",
	siena07(palg, data = sdata, effects = peff, batch = TRUE, silent = TRUE,
		useCluster = TRUE, nbrNodes = 2))
## FinDiff.method, so that the non-chunked parallel path is covered too
falg <- sienaAlgorithmCreate(nsub = 3, n3 = 300, n2start = 100, seed = 1357,
	findiff = TRUE, projname = NULL)
timeit("x9_parallel_findiff",
	siena07(falg, data = sdata, effects = peff, batch = TRUE,
		silent = TRUE, useCluster = TRUE, nbrNodes = 2))

## undirected network, model type B (forcing): calculateModelTypeBProbabilities
sym <- function(m) { m[is.na(m)] <- 0; pmax(m, t(m)) }
ufr <- sienaDependent(array(c(sym(s501), sym(s502), sym(s503)),
	dim = c(50, 50, 3)))
udata <- sienaDataCreate(ufr)
ueff <- includeEffects(getEffects(udata), transTriads)
ualg <- sienaAlgorithmCreate(nsub = 4, n3 = 1000, n2start = 100, seed = 8642,
	modelType = c(ufr = 4), projname = NULL)
timeit("x10_symmetric_B",
	siena07(ualg, data = udata, effects = ueff, batch = TRUE, silent = TRUE))

## merge into an existing result file when only some runs were requested
outpath <- out
if (!is.null(only) && file.exists(outpath)) {
	prev <- readRDS(outpath)$runs
	prev[names(runs)] <- runs
	runs <- prev
}
saveRDS(list(runs = runs, version = packageVersion("RSiena"),
	lib = lib, date = Sys.time()), file = outpath)
cat("\nSaved", out, "\n")
