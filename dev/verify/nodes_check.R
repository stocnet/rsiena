## Checks nbrNodes run as threads (Step 10).
##
## 1. Determinism: with nbrNodes = k and the same seed, two runs must give
##    identical results (the threads are always k; each simulated period has
##    its own random stream, so the scheduling does not matter).
## 2. Agreement: estimates with nbrNodes as threads must agree with those of
##    the PSOCK cluster (same algorithm, other random numbers) and with the
##    serial ones within Monte Carlo error; a second serial seed calibrates.
## 3. returnDeps: simulated networks/behaviour from threads have the same
##    structure as those of the serial code.
## 4. Timing of nbrNodes = 1, 2, 4, 8, 16 as threads and (2, 4, 8) as PSOCK.
##
## Usage: Rscript dev/verify/nodes_check.R <library path> [n3]

args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
n3 <- if (length(args) >= 2) as.integer(args[2]) else 1000L
Sys.setenv(R_LIBS = paste(c(lib, Sys.getenv("R_LIBS")), collapse = ";"))
.libPaths(c(lib, .libPaths()))
library(RSiena, lib.loc = lib)
old <- setwd(tempdir())
on.exit(setwd(old))

fr <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
drink <- sienaDependent(s50a, type = "behavior")
smoke <- coCovar(s50s[, 1])
sdata <- sienaDataCreate(fr, drink, smoke)
seff <- getEffects(sdata)
seff <- includeEffects(seff, transTrip, cycle3, inPop)
seff <- includeEffects(seff, egoX, altX, simX, interaction1 = "drink")
seff <- includeEffects(seff, simX, interaction1 = "smoke")
seff <- includeEffects(seff, avAlt, name = "drink", interaction1 = "fr")

fit <- function(nodes, seed, psock = FALSE, deps = FALSE, n3run = n3)
{
	## psock: a PSOCK cluster passed as cl instead of threads
	cl <- if (psock && nodes > 1) parallel::makeCluster(nodes) else NULL
	alg <- sienaAlgorithmCreate(nsub = 3, n3 = n3run, seed = seed,
		projname = NULL)
	t0 <- proc.time()[["elapsed"]]
	ans <- siena07(alg, data = sdata, effects = seff, batch = TRUE,
		silent = TRUE, nbrNodes = nodes, useCluster = nodes > 1,
		returnDeps = deps, cl = cl)
	el <- proc.time()[["elapsed"]] - t0  # siena07 stops cl
	list(theta = ans$theta, se = sqrt(diag(ans$covtheta)),
		tmax = ans$tconv.max, elapsed = el, sims = ans$sims,
		n2 = sum(ans$n2), ans = ans)
}

show <- function(nm, m, ref)
{
	cat(sprintf("%-14s %7.2fs  tconv.max %.3f  max|dtheta|/se vs serial %.3f  max|dtheta| %.4f\n",
		nm, m$elapsed, m$tmax, max(abs(m$theta - ref$theta) / ref$se),
		max(abs(m$theta - ref$theta))))
}

cat("\n===== determinism: nbrNodes = 4, same seed twice =====\n")
a <- fit(4, 4321)
b <- fit(4, 4321)
det <- identical(a$theta, b$theta) && identical(a$se, b$se)
cat("identical:", det, "\n")

cat("\n===== agreement (n3 =", n3, ") =====\n")
ref <- fit(1, 4321)
show("serial", ref, ref)
show("serial seed2", fit(1, 98765), ref)
show("threads 4", a, ref)
show("psock 4", fit(4, 4321, psock = TRUE), ref)
show("threads 8", fit(8, 4321), ref)
cat("theta serial :", round(ref$theta, 3), "\n")
cat("theta thr 4  :", round(a$theta, 3), "\n")

cat("\n===== returnDeps =====\n")
s <- fit(1, 11, deps = TRUE, n3run = 50)
t <- fit(4, 11, deps = TRUE, n3run = 52)
str1 <- function(x) rapply(x, function(y) c(class(y)[1], ncol(y),
	typeof(y)), how = "unlist")
cat("serial sims:", length(s$sims), " threads sims:", length(t$sims), "\n")
same <- identical(names(unlist(s$sims[[1]], recursive = FALSE)),
	names(unlist(t$sims[[1]], recursive = FALSE))) &&
	identical(str1(s$sims[[1]]), str1(t$sims[[1]]))
cat("same structure:", same, "\n")
cat("mean ties per simulated period-1 network: serial",
	mean(sapply(s$sims, function(x) nrow(x[[1]]$fr[[1]]))), " threads",
	mean(sapply(t$sims, function(x) nrow(x[[1]]$fr[[1]]))), "\n")
cat("mean simulated drink, period 2: serial",
	round(mean(sapply(s$sims, function(x) mean(x[[1]]$drink[[2]]))), 3),
	" threads",
	round(mean(sapply(t$sims, function(x) mean(x[[1]]$drink[[2]]))), 3), "\n")
gof <- sienaGOF(t$ans, OutdegreeDistribution, varName = "fr", verbose = FALSE)
cat("sienaGOF on threaded sims: p =", gof$Joint$p, "\n")

cat("\n===== finite differences with nodes as threads (forced) =====\n")
## sienaNodesAsThreads refuses findiff; force it to exercise the serial
## fallback in simstatsNodes and the per-simulation seeds in
## FiniteDifferences (the path taken when phase 1 switches to finite
## differences by itself).
orig <- RSiena:::sienaNodesAsThreads
assignInNamespace("sienaNodesAsThreads", function(z, x) TRUE, "RSiena")
fd <- function(psock)
{
	cl <- if (psock) parallel::makeCluster(2) else NULL
	alg <- sienaAlgorithmCreate(nsub = 2, n3 = 200, seed = 1357, findiff = TRUE,
		projname = NULL)
	a <- siena07(alg, data = sdata, effects = getEffects(sdata), batch = TRUE,
		silent = TRUE, nbrNodes = 2, useCluster = TRUE, cl = cl)
	a  # siena07 stops cl
}
fdT <- fd(FALSE)
assignInNamespace("sienaNodesAsThreads", orig, "RSiena")
fdP <- fd(TRUE)
cat("findiff threads vs psock: max|dtheta|/se",
	round(max(abs(fdT$theta - fdP$theta) / fdP$se), 3), " tconv.max",
	round(fdT$tconv.max, 3), round(fdP$tconv.max, 3), "\n")

cat("\n===== timing =====\n")
for (k in c(2, 4, 8, 16, 24))
{
	show(paste("threads", k), fit(k, 4321), ref)
}
for (k in c(2, 4, 8))
{
	show(paste("psock", k), fit(k, 4321, psock = TRUE), ref)
}
cat("\nDETERMINISM:", if (det) "OK" else "FAILED", "  RETURNDEPS:",
	if (same) "OK" else "FAILED", "\n")
