## How often could the change contributions of an ego be reused from the
## ego's previous ministep (idea 1.3, dev/CHANGES_robert.md 15.3)? Simulates
## chains of the method of moments (phase 3, returnChains) and counts, for
## every ministep of an ego that was chosen before in the same simulation,
## whether a tie flip since then can have changed the ego's row of
## contributions, for two kinds of effects:
##   ego-local  (outdegree, reciprocity, outAct, inAct, egoX, ...): the row of
##              ego i changes only with a flip i -> j or j -> i;
##   two-path   (transitive triplets, 3-cycles, ...): also with any flip
##              h -> k where h is a neighbour of i (in or out, at the time
##              of the flip), i.e. a two-path through h changes;
##   alter      (inPop, altX, ...): every flip j -> k changes the column k in
##              every ego's row, so a row would have to be patched.
## The share "valid" is the best possible share of ministeps whose row could
## be reused; the rest must be computed as now.
##
## Usage: Rscript dev/verify/reuse_hitrate.R <library>
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
library(RSiena, lib.loc = lib)
old <- setwd(tempdir())
on.exit(setwd(old))

hitrates <- function(label, data, eff, n)
{
	# simulate with estimated parameters, so that the share of no-change
	# ministeps is realistic
	est <- siena07(sienaAlgorithmCreate(nsub = 2, n3 = 50, seed = 1,
		projname = NULL), data = data, effects = eff, batch = TRUE,
		silent = TRUE)
	alg <- sienaAlgorithmCreate(nsub = 0, n3 = 20, seed = 1, projname = NULL,
		simOnly = TRUE)
	ans <- siena07(alg, data = data, effects = eff, batch = TRUE,
		silent = TRUE, returnChains = TRUE, prevAns = est)
	counts <- c(visits = 0, egoLocal = 0, twoPath = 0, steps = 0, flips = 0)
	x0 <- data$depvars[[1]][, , 1]
	x0[is.na(x0)] <- 0
	for (run in seq_along(ans$chain))
	{
		for (period in seq_along(ans$chain[[run]][[1]]))
		{
			# ministeps: list(aspect, variable, name, ego, alter, difference,
			# reciprocal rate, log option set prob., log choice prob., ...,
			# diagonal (12), ...); actors 0-based
			ch <- ans$chain[[run]][[1]][[period]]
			x <- if (period == 1) x0 else {
				y <- data$depvars[[1]][, , period]; y[is.na(y)] <- 0; y }
			ego <- vapply(ch, function(m) m[[4]], integer(1)) + 1L
			alter <- vapply(ch, function(m) m[[5]], integer(1)) + 1L
			diag <- vapply(ch, function(m) isTRUE(m[[12]]), logical(1))
			lastVisit <- rep(NA_integer_, n)
			# for each flip: the step and the actors whose ego-local and
			# two-path rows it invalidates
			lastLocal <- rep(0L, n)   # step of the last ego-local change
			lastTwoPath <- rep(0L, n) # step of the last two-path change
			for (s in seq_along(ego))
			{
				i <- ego[s]
				counts["steps"] <- counts["steps"] + 1
				if (!is.na(lastVisit[i]))
				{
					counts["visits"] <- counts["visits"] + 1
					if (lastLocal[i] < lastVisit[i])
						counts["egoLocal"] <- counts["egoLocal"] + 1
					if (lastTwoPath[i] < lastVisit[i])
						counts["twoPath"] <- counts["twoPath"] + 1
				}
				lastVisit[i] <- s
				if (!diag[s] && alter[s] != i)
				{
					j <- alter[s]
					counts["flips"] <- counts["flips"] + 1
					lastLocal[c(i, j)] <- s
					nb <- unique(c(i, j, which(x[i, ] > 0), which(x[, i] > 0),
						which(x[j, ] > 0), which(x[, j] > 0)))
					lastTwoPath[nb] <- s
					x[i, j] <- 1 - x[i, j]
				}
			}
		}
	}
	cat(sprintf("%-28s ministeps %6d, tie flips %5.1f%%, revisits %5.1f%%; row still valid: ego-local %5.1f%%, two-path %5.1f%% of revisits\n",
		label, counts["steps"], 100 * counts["flips"] / counts["steps"],
		100 * counts["visits"] / counts["steps"],
		100 * counts["egoLocal"] / counts["visits"],
		100 * counts["twoPath"] / counts["visits"]))
}

fr <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
d50 <- sienaDataCreate(fr)
e50 <- includeEffects(getEffects(d50), transTrip, inPop)
e50 <- setEffect(e50, density, initialValue = -2.5)
e50 <- setEffect(e50, recip, initialValue = 2)
e50 <- setEffect(e50, transTrip, initialValue = 0.4)
hitrates("s50 (n = 50)", d50, e50, 50)

## a sparse network of 300 actors (as bench_large.R)
set.seed(3)
n <- 300
w1 <- matrix(rbinom(n * n, 1, 0.015), n, n); diag(w1) <- 0
w2 <- w1; flip <- matrix(rbinom(n * n, 1, 0.006), n, n); diag(flip) <- 0
w2 <- abs(w2 - flip)
w3 <- w2; flip <- matrix(rbinom(n * n, 1, 0.006), n, n); diag(flip) <- 0
w3 <- abs(w3 - flip)
fr3 <- sienaDependent(array(c(w1, w2, w3), dim = c(n, n, 3)))
d300 <- sienaDataCreate(fr3)
e300 <- includeEffects(getEffects(d300), transTrip, inPop)
e300 <- setEffect(e300, density, initialValue = -3)
e300 <- setEffect(e300, recip, initialValue = 2)
e300 <- setEffect(e300, transTrip, initialValue = 0.4)
hitrates("synthetic (n = 300)", d300, e300, n)
