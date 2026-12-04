## Larger synthetic data set (n = 300) for profiling and timing; not part of
## the equality checks (run_examples.R).
## Usage: Rscript dev/verify/bench_large.R <lib> [n3] [out.rds] [threads] [nbrNodes] [n2start|none] [cov]
## cov: adds the covariate effects inPopX, outActX, egoXaltX, simRecipX for x
## tri: adds covariate triad / distance-2 / activity effects (transTripX,
##      simXTransTrip, altDist2, totDist2, altXOutAct for x; sameXTransTrip,
##      homXOutAct, sameXOutAct for the constant covariate xc)

args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
n3 <- if (length(args) >= 2) as.integer(args[2]) else 200
out <- if (length(args) >= 3) normalizePath(args[3], winslash = "/",
	mustWork = FALSE) else NULL
library(RSiena, lib.loc = lib)
threads <- if (length(args) >= 4) as.integer(args[4]) else 1L
options(RSiena.threads = threads)
nodes <- if (length(args) >= 5) as.integer(args[5]) else 1L
n2start <- if (length(args) >= 6 && args[6] == "none") NULL else 60
covEffects <- length(args) >= 7 && args[7] == "cov"
triEffects <- length(args) >= 7 && args[7] == "tri"
old <- setwd(tempdir()); on.exit(setwd(old))

set.seed(20261204)
n <- 300
## wave 1: clustered random network, mean out-degree about 6
grp <- rep(1:30, each = 10)
p <- ifelse(outer(grp, grp, "=="), 0.35, 0.008)
w1 <- matrix(rbinom(n * n, 1, p), n, n); diag(w1) <- 0
evolve <- function(w, frac = 0.12) {
	ties <- which(w == 1); non <- which(w == 0 & row(w) != col(w))
	k <- round(frac * length(ties))
	w[sample(ties, k)] <- 0
	## new ties: prefer reciprocation and same group
	cand <- non[sample.int(length(non), 20 * k)]
	r <- (cand - 1) %% n + 1; c <- (cand - 1) %/% n + 1
	wt <- 1 + 5 * t(w)[cand] + 3 * (grp[r] == grp[c])
	w[sample(cand, k, prob = wt)] <- 1
	w
}
w2 <- evolve(w1); w3 <- evolve(w2)
beh1 <- sample(1:5, n, replace = TRUE)
beh2 <- pmin(5, pmax(1, beh1 + sample(-1:1, n, replace = TRUE, prob = c(.2, .6, .2))))
beh3 <- pmin(5, pmax(1, beh2 + sample(-1:1, n, replace = TRUE, prob = c(.2, .6, .2))))
cov1 <- rnorm(n)

net <- sienaDependent(array(c(w1, w2, w3), dim = c(n, n, 3)))
beh <- sienaDependent(cbind(beh1, beh2, beh3), type = "behavior")
x <- coCovar(cov1)
xc <- coCovar(grp %% 4)
dat <- sienaDataCreate(net, beh, x, xc)
eff <- getEffects(dat)
eff <- includeEffects(eff, transTrip, transRecTrip, cycle3, inPop, outAct, gwespFF)
eff <- includeEffects(eff, egoX, altX, simX, interaction1 = "x")
eff <- includeEffects(eff, egoX, altX, simX, interaction1 = "beh")
eff <- includeEffects(eff, avSim, totAlt, name = "beh", interaction1 = "net")
if (covEffects)
{
	eff <- includeEffects(eff, inPopX, outActX, egoXaltX, simRecipX,
		interaction1 = "x")
}
if (triEffects)
{
	eff <- includeEffects(eff, transTripX, simXTransTrip, altDist2, totDist2,
		altXOutAct, interaction1 = "x")
	eff <- includeEffects(eff, sameXTransTrip, homXOutAct, sameXOutAct,
		interaction1 = "xc")
}
alg <- sienaAlgorithmCreate(nsub = 1, n2start = n2start, n3 = n3, seed = 31415,
	projname = NULL)
t0 <- proc.time()[["elapsed"]]
ans <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE,
	nbrNodes = nodes, useCluster = nodes > 1)
el <- proc.time()[["elapsed"]] - t0
cat(sprintf("bench_large: threads %d nodes %d elapsed %.2f s tconv.max %.3f phase-2 iterations %d (x %d sims)\n",
	threads, nodes, el, ans$tconv.max, ans$n - ans$phase1Its - ans$n3, nodes))
print(round(cbind(theta = ans$theta, se = ans$se), 4))
if (!is.null(out)) saveRDS(list(theta = ans$theta, se = ans$se,
	elapsed = el), out)
