## Consistency check of all evaluation effects (development tool).
## For every effect available for a rich data set, the C++ function
## checkEffectContributions compares the contribution used in the simulation
## with the change of the effect's own actor statistic:
##   network:  contribution(i -> j) == s_i(with tie) - s_i(without tie)
##   behavior: contribution(i, d)   == s_i(z_i + d) - s_i(z_i), d = -1, +1
## and the batched network contributions with the single ones.
## The check runs inside siena07 (simOnly, a trace on terminateFRAN), where
## the C++ data and model exist, on the state at the start of period 1 after
## random changes (ties toggled, behavior values changed).
## Usage: Rscript dev/verify/effects_check.R <lib> <out.rds> [chunk size]
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
library(RSiena, lib.loc = lib)
chunk <- if (length(args) >= 3) as.integer(args[3]) else 25L
old <- setwd(tempdir()); on.exit(setwd(old))

fr <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
w2 <- sienaDependent(array(c(s502, s503, s501), dim = c(50, 50, 3)))
drink <- sienaDependent(s50a, type = "behavior")
smoke <- sienaDependent(s50s, type = "behavior")
x <- coCovar(s50a[, 1])
xu <- coCovar(s50a[, 1], centered = FALSE)
set.seed(3)
z <- coCovar(round(rnorm(50), 2))                    # non-integer
sm <- varCovar(s50s[, 1:2])
dmat <- matrix(rbinom(2500, 1, 0.1), 50, 50); diag(dmat) <- 0
dyad <- coDyadCovar(dmat)
vd <- varDyadCovar(array(c(dmat, t(dmat)), dim = c(50, 50, 2)))
dat <- sienaDataCreate(fr, w2, drink, smoke, x, xu, z, sm, dyad, vd)
base <- getEffects(dat)

## all evaluation effects, except rate and interaction placeholders
## (w2 and smoke have the same effects as fr and drink: checked as their
## interaction variables only)
cand <- which(base$type == "eval" & !base$include &
	base$name %in% c("fr", "drink") &
	!(base$shortName %in% c("unspInt", "behUnspInt", "contUnspInt")))
cat(length(cand), "candidate effects\n")

checkResult <- NULL
trace("terminateFRAN", where = asNamespace("RSiena"), print = FALSE,
	tracer = quote({
		f <- FRANstore()
		checkResult <<- .Call(RSiena:::C_checkEffectContributions,
			f$pData, f$pModel, f$myeffects, z$theta, 0L, 12L, 200L)
	}))

runSet <- function(rows)
{
	eff <- base
	eff$include[rows] <- TRUE
	alg <- sienaAlgorithmCreate(nsub = 0, simOnly = TRUE, n3 = 10, cond = FALSE,
		seed = 1, projname = NULL)
	checkResult <<- NULL
	set.seed(17)
	a <- tryCatch(suppressWarnings(siena07(alg, data = dat, effects = eff,
		batch = TRUE, silent = TRUE)), error = function(e) e)
	if (inherits(a, "error") || is.null(checkResult))
	{
		return(if (inherits(a, "error")) conditionMessage(a) else "no result")
	}
	as.data.frame(checkResult, stringsAsFactors = FALSE)
}

results <- list(); failed <- list()
t0 <- proc.time()[["elapsed"]]
for (s in split(cand, ceiling(seq_along(cand) / chunk)))
{
	r <- runSet(s)
	if (is.character(r))
	{
		## run the effects of this chunk one at a time
		for (k in s)
		{
			r1 <- runSet(k)
			if (is.character(r1))
			{
				failed[[length(failed) + 1]] <- data.frame(name = base$name[k],
					shortName = base$shortName[k],
					interaction1 = base$interaction1[k],
					interaction2 = base$interaction2[k], error = r1)
			}
			else results[[length(results) + 1]] <- r1
		}
	}
	else results[[length(results) + 1]] <- r
	cat(sprintf("%4d / %d effects, %d failed, %.0f s\n", max(match(s, cand)),
		length(cand), length(failed), proc.time()[["elapsed"]] - t0))
}
res <- unique(do.call(rbind, results))
failed <- do.call(rbind, failed)
cat("checked", nrow(res), "effect rows in",
	round(proc.time()[["elapsed"]] - t0, 1), "s;", NROW(failed), "failed\n")
tol <- 1e-8
scale <- pmax(1, res$maxAbsContribution)
res$batchMismatch <- res$maxBatchDiff != 0 | is.na(res$maxBatchDiff)
## (A) / (B): the contributions are not the changes of a function s_i
res$notChange <- res$maxToggleDiff > tol * scale | res$maxPathDiff > tol * scale |
	is.na(res$maxToggleDiff) | is.na(res$maxPathDiff)
## the actor statistic is not the s_i of the contributions (may be by design)
res$statDiffers <- res$maxDiff > tol * scale | is.na(res$maxDiff)
res <- res[!duplicated(res[, c("variable", "effect", "interaction1",
	"interaction2")]), ]
cat(nrow(res), "distinct effects;", sum(res$batchMismatch), "batch mismatches;",
	sum(res$notChange), "not a change statistic (A/B);",
	sum(res$statDiffers & !res$notChange),
	"other: actor statistic differs\n")
options(width = 200)
show <- function(d) print(with(d, data.frame(var = variable, effect,
	i1 = interaction1, i2 = interaction2, toggle = signif(maxToggleDiff, 3),
	path = signif(maxPathDiff, 3), stat = signif(maxDiff, 3),
	batch = signif(maxBatchDiff, 3), c = signif(worstContribution, 4),
	ds = signif(worstStatChange, 4))), row.names = FALSE)
cat("\n== batch mismatches\n"); show(res[res$batchMismatch, ])
cat("\n== not a change statistic\n"); show(res[res$notChange, ])
cat("\n== actor statistic differs (contributions consistent)\n")
show(res[res$statDiffers & !res$notChange, ])
if (!is.null(failed)) { cat("\nnot run:\n"); print(failed, row.names = FALSE) }
saveRDS(list(res = res, failed = failed), args[2])