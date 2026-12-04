## Times a multi-process estimation; phase 3 dominates (n3 large, nsub small).
## Usage: Rscript dev/verify/bench_parallel.R <lib> <nodes> <n3>
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
nodes <- as.integer(args[2]); n3 <- as.integer(args[3])
library(RSiena, lib.loc = lib)
setwd(tempdir())
fr <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
sdata <- sienaDataCreate(fr)
eff <- includeEffects(getEffects(sdata), transTrip)
alg <- sienaAlgorithmCreate(nsub = 1, n2start = 50, n3 = n3, seed = 99,
	projname = NULL)
t0 <- proc.time()[["elapsed"]]
ans <- siena07(alg, data = sdata, effects = eff, batch = TRUE, silent = TRUE,
	useCluster = (nodes > 1), nbrNodes = max(nodes, 2))
el <- proc.time()[["elapsed"]] - t0
cat(sprintf("lib=%s nodes=%d n3=%d elapsed=%.2fs\n", basename(dirname(lib)),
	nodes, n3, el))
cat("theta:", format(ans$theta, digits = 10), "\n")
cat("se:   ", format(ans$se, digits = 10), "\n")
