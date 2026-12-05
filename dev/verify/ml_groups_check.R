## ML identity check for multi-group data (the 8 small groups of model B in
## multi_baseline.R), prML = 1 and 2. ml_check.R has only one group.
## Usage: Rscript dev/verify/ml_groups_check.R <lib> <out.rds>
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
library(RSiena, lib.loc = lib)
load("data/smallNetworks.rda") # also for the original RSiena
old <- setwd(tempdir())
on.exit(setwd(old))
mData <- list()
for (i in 1:8)
{
	net <- as_dependent_rsiena(array(c(smallNetworks[[1]],
		smallNetworks[[i+1]]), dim = c(5, 5, 2)), allowOnly = FALSE)
	num <- as_covariate_rsiena(rep(i, 5), warn = FALSE)
	mData[[i]] <- make_data_rsiena(net, num)
}
multiData <- make_group_rsiena(mData)
eff <- make_specification(multiData)
eff <- set_effect(eff, transTrip, verbose = FALSE)
res <- list()
for (prML in 1:2)
{
	invisible(capture.output(a <- siena(multiData, effects = eff,
		control_algo = set_algorithm_saom(maxlike = TRUE, prML = prML,
			n3 = 200, nsub = 2, seed = 77), batch = TRUE, silent = TRUE)))
	res[[paste0("prML", prML)]] <- a[c("theta", "covtheta", "sf")]
	cat("prML", prML, "theta", round(a$theta, 4), "\n")
}
saveRDS(res, args[2])
