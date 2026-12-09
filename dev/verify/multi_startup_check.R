## The initial global estimate of multi_siena (model B of multi_baseline.R,
## no prevAns): the same siena() call as initializeBayes makes, for the
## seeds of multi_stat_check.R. Saves theta per seed.
## Usage: Rscript dev/verify/multi_startup_check.R <lib> <out.rds>
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
library(RSiena, lib.loc = lib)
load("data/smallNetworks.rda")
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
eff <- set_effect(eff, density, random = TRUE, verbose = FALSE)
eff <- set_effect(eff, recip, random = TRUE, verbose = FALSE)
eff <- set_effect(eff, transTrip, random = TRUE, verbose = FALSE)
eff <- set_effect(eff, egoX, covar1 = "num", verbose = FALSE)
res <- list()
for (seed in c(101, 202, 303, 404, 505, 606, 707, 808, 909, 1010, 1111, 1212))
{
	invisible(capture.output(a <- siena(data = multiData, effects = eff,
		control_model = set_model_saom(),
		control_algo = set_algorithm_saom(n3 = 500, nsub = 2, cond = FALSE,
			firstg = 0.1, seed = seed),
		control_out = set_output_saom(lessMem = TRUE),
		thetaBound = Inf, batch = TRUE, silent = TRUE)))
	res[[as.character(seed)]] <- a$theta
}
saveRDS(res, args[2])
