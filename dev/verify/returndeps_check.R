## Checks returnDeps = k (a number): only k simulations of phase 3 are kept.
##
## For each way of running (serial, nbrNodes as threads, a PSOCK cluster in
## cl, ML serial, ML with nbrNodes as threads), with the same seed:
## 1. the estimates (theta, covtheta, sf) are identical for returnDeps =
##    TRUE, k and k >= n3, and with the method of moments also for FALSE
##    (with maximum likelihood, TRUE and FALSE differ already in the original
##    package: see "Potential bugs", returnDeps and ML rate scores);
## 2. returnDeps = k keeps exactly k simulations, and they are identical to
##    the simulations ceiling(i * n3 / k) of returnDeps = TRUE;
## 3. k >= n3 is the same as TRUE, 0 the same as FALSE;
## 4. sienaGOF (method of moments only) works on the result; the object is
##    smaller.
## Also: invalid values of returnDeps give an error.
##
## Usage: Rscript dev/verify/returndeps_check.R <library path> [n3] [k]

args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
n3 <- if (length(args) >= 2) as.integer(args[2]) else 200L
k <- if (length(args) >= 3) as.integer(args[3]) else 30L
Sys.setenv(R_LIBS = paste(c(lib, Sys.getenv("R_LIBS")), collapse = ";"))
.libPaths(c(lib, .libPaths()))
library(RSiena, lib.loc = lib)
old <- setwd(tempdir())
on.exit(setwd(old))

fr <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
drink <- sienaDependent(s50a, type = "behavior")
sdata <- sienaDataCreate(fr, drink)
seff <- includeEffects(getEffects(sdata), transTrip)
seff <- includeEffects(seff, egoX, altX, simX, interaction1 = "drink")
ndata <- sienaDataCreate(fr)
neff <- includeEffects(getEffects(ndata), transTrip)

run <- function(mode, deps)
{
	ml <- mode %in% c("ml", "mlnodes")
	nodes <- switch(mode, nodes = 4, psock = 2, mlnodes = 4, 1)
	cl <- if (mode == "psock") parallel::makeCluster(2) else NULL
	alg <- sienaAlgorithmCreate(nsub = 2, n3 = n3, seed = 77, maxlike = ml,
		projname = NULL)
	siena07(alg, data = if (ml) ndata else sdata,
		effects = if (ml) neff else seff, batch = TRUE, silent = TRUE,
		nbrNodes = nodes, useCluster = nodes > 1, cl = cl,
		returnDeps = deps)  # siena07 stops cl
}

same <- function(a, b)
	identical(a$theta, b$theta) && identical(a$covtheta, b$covtheta) &&
	identical(a$sf, b$sf)

ok <- TRUE
for (mode in c("serial", "nodes", "psock", "ml", "mlnodes"))
{
	aF <- run(mode, FALSE)
	aT <- run(mode, TRUE)
	aK <- run(mode, k)
	aBig <- run(mode, n3 + 100)
	a0 <- run(mode, 0)
	keep <- ceiling(seq_len(k) * aT$n3 / k)
	ml <- mode %in% c("ml", "mlnodes")
	r <- c(
		estimates = same(aT, aK) && same(aT, aBig) && same(aF, a0) &&
			(ml || same(aF, aT)),
		nTRUE = length(aT$sims) == aT$n3,
		nK = length(aK$sims) == k,
		simsK = identical(aK$sims, aT$sims[keep]),
		big = identical(aBig$sims, aT$sims),
		zero = identical(a0$sims, aF$sims) &&
			identical(a0$returnDeps, aF$returnDeps))
	gofOK <- ml || tryCatch({
		g <- sienaGOF(aK, OutdegreeDistribution, varName = "fr",
			verbose = FALSE)
		is.numeric(g$Joint$p)
	}, error = function(e) {cat("sienaGOF error:", conditionMessage(e), "\n");
		FALSE})
	r <- c(r, gof = gofOK)
	cat(sprintf("%-8s %s  size TRUE %.1f MB, k %.1f MB\n", mode,
		paste(names(r), r, sep = "=", collapse = " "),
		object.size(aT$sims) / 2^20, object.size(aK$sims) / 2^20))
	ok <- ok && all(r)
}

bad <- list(2.5, -1, NA, c(1, 2), "yes")
errs <- vapply(bad, function(v)
	inherits(tryCatch(run("serial", v), error = function(e) e), "error"),
	logical(1))
cat("invalid values rejected:", all(errs), "\n")
ok <- ok && all(errs)
cat("\nRETURNDEPS:", if (ok) "OK" else "FAILED", "\n")
