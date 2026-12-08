## Probe the contribution classes of all network effects.
## Usage: Rscript probe.R <lib> <variant 1|2|3> <probe file> [type eval|creation]
args <- commandArgs(trailingOnly = TRUE)
library(RSiena, lib.loc = args[1])
variant <- as.integer(args[2])
type <- if (length(args) >= 4) args[4] else "eval"
Sys.setenv(RSIENA_FASTPATH = if (length(args) >= 5) args[5] else "probe", RSIENA_FASTPATH_PROBE_FILE = args[3])
setwd(tempdir())
set.seed(100 + variant)
n <- 50
waves <- list(s501, s502, s503)
if (variant == 2) {
	waves <- lapply(waves, function(w) { p <- sample(n); w[p, p] })
}
if (variant == 3) {
	## denser network (union of waves) to exercise larger neighbourhoods
	waves <- list(pmax(s501, s502), pmax(s502, s503), pmax(s501, s503))
}
net <- sienaDependent(array(unlist(waves), dim = c(n, n, 3)))
w2 <- lapply(waves, function(w) w[sample(n), sample(n)])
net2 <- sienaDependent(array(unlist(w2), dim = c(n, n, 3)))
drinkv <- s50a
drinkv[sample(length(drinkv), 6)] <- NA
drink <- sienaDependent(drinkv, type = "behavior")
x <- coCovar(rnorm(n))
xcv <- sample(1:3, n, replace = TRUE); xcv[sample(n, 3)] <- NA
xc <- coCovar(xcv)
vv <- matrix(sample(1:3, n * 2, replace = TRUE), n, 2)
v <- varCovar(vv)
wd <- matrix(rnorm(n * n), n, n); diag(wd) <- 0
w <- coDyadCovar(wd)
d <- sienaDataCreate(net, net2, drink, x, xc, v, w)
eff <- getEffects(d)
sel <- which(eff$name == "net" & eff$type == type & !eff$include &
	eff$shortName != "RateX" & !grepl("^rate|Rate", eff$shortName))
cat("effects to probe:", length(sel), "\n")
alg <- sienaAlgorithmCreate(simOnly = TRUE, n3 = 12, nsub = 0,
	seed = variant, projname = NULL)
run <- function(idx)
{
	e <- eff
	e$include[idx] <- TRUE
	## some movement: small random parameters for the probed effects
	e$initialValue[idx] <- round(rnorm(length(idx), 0, 0.05), 3)
	r <- try(siena07(alg, data = d, effects = e, batch = TRUE, silent = TRUE),
		silent = TRUE)
	if (!inherits(r, "try-error")) return(invisible(0))
	if (length(idx) == 1)
	{
		cat("failed:", eff$shortName[idx], eff$interaction1[idx],
			eff$interaction2[idx], ":", gsub("\n", " ", as.character(r)), "\n")
		return(invisible(1))
	}
	h <- length(idx) %/% 2
	run(idx[1:h]); run(idx[(h + 1):length(idx)])
}
## blocks of 40 effects
for (b in split(sel, ceiling(seq_along(sel) / 40))) run(b)
cat("done\n")
