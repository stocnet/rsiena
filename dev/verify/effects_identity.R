## Identity check for effects with batched contributions (Steps 11-12).
## Simulates (simOnly, no estimation) with nonzero parameters for every
## effect in a group, so that each contribution affects the simulated
## statistics, and saves the statistics. Run with two builds and compare: the
## statistics (sf, and the scores ssc) must be identical.
## Usage: Rscript dev/verify/effects_identity.R <lib> <out.rds> [n3]
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
library(RSiena, lib.loc = lib)
n3 <- if (length(args) >= 3) as.integer(args[3]) else 60L
## RSIENA_THREADS=k: options(RSiena.threads = k) (1: serial simulation)
if (nzchar(Sys.getenv("RSIENA_THREADS")))
{
	options(RSiena.threads = as.integer(Sys.getenv("RSIENA_THREADS")))
}
old <- setwd(tempdir()); on.exit(setwd(old))

fr <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
## a second network (for the two-network effects): friendship shifted by a
## wave, so it differs from fr
w2 <- sienaDependent(array(c(s502, s503, s501), dim = c(50, 50, 3)))
drink <- sienaDependent(s50a, type = "behavior")
xa <- s50a[, 1]; xa[c(3, 17, 40)] <- NA
x <- coCovar(xa)                                  # centered, with missings
xu <- coCovar(s50a[, 1], centered = FALSE)
sm <- varCovar(s50s[, 1:2])
set.seed(5)
dmat <- matrix(rbinom(2500, 1, 0.1), 50, 50); diag(dmat) <- 0
dyad <- coDyadCovar(dmat)
dat <- sienaDataCreate(fr, w2, drink, x, xu, sm, dyad)
base <- getEffects(dat)

add <- function(eff, names, name = "fr", interaction1 = "", interaction2 = "",
	parameter = NULL)
{
	for (nm in names)
	{
		ok <- any(eff$shortName == nm & eff$name == name &
			eff$interaction1 == interaction1 & eff$interaction2 == interaction2)
		if (!ok)
		{
			cat("  (not available:", nm, name, interaction1, interaction2, ")\n")
			next
		}
		eff <- includeEffects(eff, nm, name = name,
			interaction1 = interaction1, interaction2 = interaction2,
			character = TRUE, verbose = FALSE)
	}
	eff
}

groups <- list()
## activity / ego-only and covariate triad effects, constant covariate
e <- add(base, c("altXOutAct", "sameXOutAct", "diffXOutAct", "sameXReciAct",
	"diffXReciAct", "crossXOutAct", "homXOutAct", "transTripX", "simXTransTrip",
	"sameXTransTrip", "diffXTransTrip", "sameXTransRecTrip", "diffXTransRecTrip",
	"homXTransTrip", "homXTransRecTrip", "jumpXTransTrip"), interaction1 = "x")
e <- add(e, "outXMore", interaction1 = "xu")
e <- setEffect(e, outXMore, interaction1 = "xu", parameter = 2)
e <- add(e, "avDeg")
groups$triads_x <- e
## the same with a changing covariate and a behavior variable as covariate
e <- add(base, c("altXOutAct", "sameXOutAct", "crossXOutAct", "homXOutAct",
	"transTripX", "simXTransTrip", "sameXTransTrip", "homXTransTrip",
	"jumpXTransTrip"), interaction1 = "sm")
e <- add(e, c("altXOutAct", "homXOutAct", "transTripX", "simXTransTrip",
	"sameXTransTrip", "jumpXTransTrip"), interaction1 = "drink")
groups$triads_sm_beh <- e
## distance-2 covariate effects and the degree functions
e <- add(base, c("altDist2", "totDist2", "altInDist2", "totInDist2",
	"simDist2", "simEgoDist2", "simEgoInDist2", "inPopX", "outActX"),
	interaction1 = "x")
e <- add(e, c("altDist2", "totDist2", "simDist2"), interaction1 = "sm")
e <- add(e, c("altDist2", "totInDist2"), interaction1 = "drink")
groups$dist2 <- e
## two-network effects
e <- add(base, c("avDegIntn", "dist2OutInActIntn", "outOutActIntn",
	"outOutAvIntn", "doubleOutAct"), interaction1 = "w2")
e <- add(e, c("homCovNetNet", "jumpFrom", "jumpSharedIn", "homCovNetNetIn",
	"sameWWClosure", "diffWWClosure", "jumpWWClosure", "contrastCovNetNet",
	"allDifCovNetNet", "contrastCovNetNetIn", "allDifCovNetNetIn",
	"sameWXClosure", "diffWXClosure", "homWXClosure", "jumpWXClosure",
	"sameXWClosure", "diffXWClosure"), interaction1 = "w2", interaction2 = "x")
e <- add(e, "toU", interaction1 = "w2", interaction2 = "dyad")
groups$twonet <- e
## user-defined interactions (NetworkInteractionEffect, batched)
e <- includeEffects(base, transTrip, inPop)
e <- includeEffects(e, egoX, altX, inPopX, outActX, altXOutAct, interaction1 = "x")
e <- includeInteraction(e, egoX, altX, interaction1 = c("x", "x"))
e <- includeInteraction(e, transTrip, egoX, interaction1 = c("", "x"))
e <- includeInteraction(e, inPopX, outActX, egoX,
	interaction1 = c("x", "x", "x"))
groups$interactions <- e

res <- list()
t0 <- proc.time()[["elapsed"]]
for (g in names(groups))
{
	eff <- groups[[g]]
	inc <- eff$include & eff$type != "rate" & !grepl("^Rate|rate", eff$shortName)
	## nonzero parameters (alternating signs) so that every contribution
	## matters; the basic effects keep their default starting values
	newOnes <- inc & !(eff$shortName %in% c("density", "recip", "linear",
		"quad", "avAlt"))
	k <- sum(newOnes)
	eff$initialValue[newOnes] <- 0.1 * rep(c(1, -1), length.out = k)
	tg <- proc.time()[["elapsed"]]
	alg <- sienaAlgorithmCreate(nsub = 0, simOnly = TRUE, n3 = n3, seed = 4242,
		projname = NULL)
	a <- tryCatch(siena07(alg, data = dat, effects = eff, batch = TRUE,
		silent = TRUE), error = function(e) e)
	if (inherits(a, "error"))
	{
		cat(g, ": ERROR", conditionMessage(a), "\n")
		res[[g]] <- list(error = conditionMessage(a))
		next
	}
	cat(sprintf("%-14s effects %3d  mean |sf| %.4f  %.2f s\n", g, sum(inc),
		mean(abs(a$sf)), proc.time()[["elapsed"]] - tg))
	res[[g]] <- list(sf = a$sf, ssc = a$ssc, names = eff$effectName[eff$include])
}
cat("elapsed", round(proc.time()[["elapsed"]] - t0, 2), "s\n")
saveRDS(res, args[2])
