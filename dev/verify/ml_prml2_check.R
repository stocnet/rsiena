## ML identity check with prML = 2 (the insert / delete permute moves used
## by multi_siena); ml_check.R uses the default prML = 1.
## Usage: Rscript dev/verify/ml_prml2_check.R <lib> <out.rds>
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
library(RSiena, lib.loc = lib)
old <- setwd(tempdir())
on.exit(setwd(old))
net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
dat <- sienaDataCreate(net)
eff <- getEffects(dat)
eff <- includeEffects(eff, transTrip, cycle3, inPop, verbose = FALSE)
res <- list()
for (prML in 1:2)
{
	alg <- sienaAlgorithmCreate(maxlike = TRUE, prML = prML, n3 = 200,
		nsub = 2, seed = 77, projname = NULL)
	invisible(capture.output(a <- siena07(alg, data = dat, effects = eff,
		batch = TRUE, silent = TRUE)))
	res[[paste0("prML", prML)]] <- a[c("theta", "covtheta", "sf")]
	cat("prML", prML, "theta", round(a$theta, 4), "\n")
}
saveRDS(res, args[2])
