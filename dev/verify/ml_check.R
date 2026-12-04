## ML identity check: maximum likelihood estimation for a network model, a
## network model with missing data, and a network + behavior model.
## Run with two builds and compare: theta, covtheta, sf must be identical
## (for changes meant to be bit-identical).
## Usage: Rscript dev/verify/ml_check.R <lib> <out.rds> [n3]
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
library(RSiena, lib.loc = lib)
n3 <- if (length(args) >= 3) as.integer(args[3]) else 200L
## RSIENA_THREADS=k: options(RSiena.threads = k) (1: serial, one chain)
if (nzchar(Sys.getenv("RSIENA_THREADS")))
{
	options(RSiena.threads = as.integer(Sys.getenv("RSIENA_THREADS")))
}
old <- setwd(tempdir()); on.exit(setwd(old))
res <- list()
run <- function(name, alg, data, eff) {
	t0 <- proc.time()[["elapsed"]]
	a <- siena07(alg, data = data, effects = eff, batch = TRUE, silent = TRUE)
	el <- proc.time()[["elapsed"]] - t0
	cat(sprintf("%-10s %6.2f s  theta %s\n", name, el,
		paste(round(a$theta, 4), collapse = " ")))
	res[[name]] <<- list(theta = a$theta, se = sqrt(diag(a$covtheta)),
		covtheta = a$covtheta, sf = a$sf, elapsed = el)
}
## s50 network, 2 waves
fr2 <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
d1 <- sienaDataCreate(fr2)
e1 <- includeEffects(getEffects(d1), transTrip, inPop)
run("net", sienaAlgorithmCreate(maxlike = TRUE, nsub = 2, n3 = n3, seed = 777,
	projname = NULL), d1, e1)
## missing tie values
fm <- s502; fm[sample(2500, 60)] <- NA
fr3 <- sienaDependent(array(c(s501, fm, s503), dim = c(50, 50, 3)))
d2 <- sienaDataCreate(fr3)
e2 <- includeEffects(getEffects(d2), transTrip)
run("missing", sienaAlgorithmCreate(maxlike = TRUE, nsub = 2, n3 = n3,
	seed = 123, projname = NULL), d2, e2)
## network + behavior
drink <- sienaDependent(s50a[, 1:2], type = "behavior")
d3 <- sienaDataCreate(fr2, drink)
e3 <- includeEffects(getEffects(d3), transTrip)
e3 <- includeEffects(e3, egoX, altX, simX, interaction1 = "drink")
e3 <- includeEffects(e3, avSim, name = "drink", interaction1 = "fr2")
run("netbeh", sienaAlgorithmCreate(maxlike = TRUE, nsub = 2, n3 = n3,
	seed = 31, projname = NULL), d3, e3)
saveRDS(res, args[2])
