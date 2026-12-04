## Convergence with many nodes: tconv.max and |dtheta|/se vs a long serial
## run, for several seeds. Usage: Rscript nodes_many.R <lib> <nodes,...> [psock]
## (RSIENA_NODESCALING=legacy for the phase 2 scaling before Step 10)
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
nodesList <- as.integer(strsplit(args[2], ",")[[1]])
psock <- length(args) >= 3 && args[3] == "psock"
Sys.setenv(R_LIBS = paste(c(lib, Sys.getenv("R_LIBS")), collapse = ";"))
.libPaths(c(lib, .libPaths()))
library(RSiena, lib.loc = lib)
setwd(tempdir())
fr <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
drink <- sienaDependent(s50a, type = "behavior")
smoke <- coCovar(s50s[, 1])
sdata <- sienaDataCreate(fr, drink, smoke)
seff <- getEffects(sdata)
seff <- includeEffects(seff, transTrip, cycle3, inPop)
seff <- includeEffects(seff, egoX, altX, simX, interaction1 = "drink")
seff <- includeEffects(seff, simX, interaction1 = "smoke")
seff <- includeEffects(seff, avAlt, name = "drink", interaction1 = "fr")
options(RSiena.nodeThreads = !psock)
if (nzchar(Sys.getenv("RSIENA_NODESCALING")))
	options(RSiena.nodeScaling = Sys.getenv("RSIENA_NODESCALING"))
cat("RSiena.nodeScaling:", getOption("RSiena.nodeScaling", "default"), "\n")
run <- function(nodes, seed, n3 = 1000)
{
	alg <- sienaAlgorithmCreate(nsub = 3, n3 = n3, seed = seed, projname = NULL)
	t0 <- proc.time()[["elapsed"]]
	a <- siena07(alg, data = sdata, effects = seff, batch = TRUE, silent = TRUE,
		nbrNodes = nodes, useCluster = nodes > 1)
	list(theta = a$theta, se = sqrt(diag(a$covtheta)), tmax = a$tconv.max,
		el = proc.time()[["elapsed"]] - t0, n2 = a$n - a$phase1Its - a$n3)
}
ref <- run(1, 2024, 4000)
cat("reference (serial, n3 = 4000) tconv.max", round(ref$tmax, 3), "\n")
for (k in nodesList)
{
	for (seed in c(11, 22, 33, 44))
	{
		m <- run(k, seed)
		cat(sprintf("%s nodes %2d seed %d: %6.2fs tconv.max %.3f max|dtheta|/se %.3f phase-2 iterations %s\n",
			if (psock) "psock" else "threads", k, seed, m$el, m$tmax,
			max(abs(m$theta - ref$theta) / ref$se),
			paste(m$n2, collapse = "/")))
	}
}
