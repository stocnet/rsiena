## Checks threaded forward simulation (options(RSiena.threads = k)).
##
## 1. Determinism: with k > 1 the results must not depend on k (every
##    simulated period has its own random stream seeded from R's seed).
## 2. Agreement: estimates with threads must agree with the serial ones
##    within Monte Carlo error; for calibration the serial model is also run
##    with a second seed (seed-to-seed variation of the same size is expected).
##
## Usage: Rscript dev/verify/threads_check.R <library path> [n3]

args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
n3 <- if (length(args) >= 2) as.integer(args[2]) else 1000L
Sys.setenv(R_LIBS = paste(c(lib, Sys.getenv("R_LIBS")), collapse = ";"))
.libPaths(c(lib, .libPaths()))
library(RSiena, lib.loc = lib)
old <- setwd(tempdir())
on.exit(setwd(old))

fit <- function(threads, seed, data, eff, cond = FALSE) {
	options(RSiena.threads = threads)
	alg <- sienaAlgorithmCreate(nsub = 3, n3 = n3, seed = seed,
		projname = NULL, cond = cond)
	t0 <- proc.time()[["elapsed"]]
	ans <- siena07(alg, data = data, effects = eff, batch = TRUE,
		silent = TRUE)
	el <- proc.time()[["elapsed"]] - t0
	options(RSiena.threads = 1L)
	list(theta = ans$theta, se = sqrt(diag(ans$covtheta)), rate = ans$rate,
		tmax = ans$tconv.max, elapsed = el)
}

report <- function(label, models) {
	cat("\n=====", label, "=====\n")
	ref <- models[["serial"]]
	for (nm in names(models)) {
		m <- models[[nm]]
		z <- max(abs(m$theta - ref$theta) / ref$se)
		cat(sprintf("%-10s %7.2fs  tconv.max %.3f  max|dtheta|/se vs serial %.3f  max|dtheta| %.4f\n",
			nm, m$elapsed, m$tmax, z, max(abs(m$theta - ref$theta))))
	}
	same <- identical(models[["t2"]]$theta, models[["t8"]]$theta) &&
		identical(models[["t2"]]$se, models[["t8"]]$se)
	cat("threads 2 vs 8 identical:", same, "\n")
	cat("theta serial:", round(ref$theta, 3), "\n")
	cat("theta t8    :", round(models[["t8"]]$theta, 3), "\n")
	same
}

## s50 network + behaviour (3 waves = 2 periods)
fr <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
drink <- sienaDependent(s50a, type = "behavior")
smoke <- coCovar(s50s[, 1])
sdata <- sienaDataCreate(fr, drink, smoke)
seff <- getEffects(sdata)
seff <- includeEffects(seff, transTrip, cycle3, inPop)
seff <- includeEffects(seff, egoX, altX, simX, interaction1 = "drink")
seff <- includeEffects(seff, simX, interaction1 = "smoke")
seff <- includeEffects(seff, avAlt, name = "drink", interaction1 = "fr")

ok1 <- report("s50 network + behaviour", list(
	serial = fit(1, 4321, sdata, seff),
	serial2 = fit(1, 98765, sdata, seff),
	t2 = fit(2, 4321, sdata, seff),
	t8 = fit(8, 4321, sdata, seff)))

## conditional estimation (uses simulated time / target changes)
cdata <- sienaDataCreate(sienaDependent(array(c(s501, s502, s503),
	dim = c(50, 50, 3))))
ceff <- includeEffects(getEffects(cdata), transTrip, cycle3)
ok2 <- report("s50 conditional", list(
	serial = fit(1, 1293, cdata, ceff, cond = TRUE),
	serial2 = fit(1, 555, cdata, ceff, cond = TRUE),
	t2 = fit(2, 1293, cdata, ceff, cond = TRUE),
	t8 = fit(8, 1293, cdata, ceff, cond = TRUE)))

## multiple groups (2 groups x 2 periods = 4 tasks per simulation)
g1 <- sienaDataCreate(gfr = sienaDependent(array(c(s501, s502, s503),
	dim = c(50, 50, 3))))
g2 <- sienaDataCreate(gfr = sienaDependent(array(c(s503, s502, s501),
	dim = c(50, 50, 3))))
gdata <- sienaGroupCreate(list(g1, g2))
geff <- includeEffects(getEffects(gdata), transTrip)
ok3 <- report("two groups", list(
	serial = fit(1, 2468, gdata, geff),
	serial2 = fit(1, 1111, gdata, geff),
	t2 = fit(2, 2468, gdata, geff),
	t8 = fit(8, 2468, gdata, geff)))

cat("\nDETERMINISM:", if (ok1 && ok2 && ok3) "OK" else "FAILED", "\n")
