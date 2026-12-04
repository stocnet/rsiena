## Covariate effects (Step 11): runs models with the effects whose code
## changed (egoX, altX, simX, sameX, higher, egoXaltX, simRecipX, inPopX,
## outPopX, inActX, outActX, sqrt versions) for a constant covariate with
## missing values, an uncentered covariate, a changing covariate and a
## dependent behavior variable as covariate, by MoM and ML.
## Run it with two builds and compare: the results must be identical.
## Usage: Rscript dev/verify/cov_effects_check.R <lib> <out.rds>
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
library(RSiena, lib.loc = lib)
old <- setwd(tempdir()); on.exit(setwd(old))

fr <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
drink <- sienaDependent(s50a, type = "behavior")
xa <- s50a[, 1]; xa[c(3, 17, 40)] <- NA
x <- coCovar(xa)                                  # centered, with missings
xu <- coCovar(s50a[, 1], centered = FALSE)        # >= 0, for sqrt versions
sm <- varCovar(s50s[, 1:2])                       # changing covariate
dat <- sienaDataCreate(fr, drink, x, xu, sm)

run <- function(eff, alg) {
	a <- siena07(alg, data = dat, effects = eff, batch = TRUE, silent = TRUE)
	list(theta = a$theta, covtheta = a$covtheta, sf = a$sf, dfra = a$dfra)
}
res <- list()
t0 <- proc.time()[["elapsed"]]

eff <- getEffects(dat)
eff <- includeEffects(eff, egoX, altX, simX, sameX, higher, egoXaltX,
	simRecipX, inPopX, outPopX, inActX, outActX, interaction1 = "x")
eff <- includeEffects(eff, inPopX, outActX, interaction1 = "xu")
eff <- setEffect(eff, inPopX, interaction1 = "xu", parameter = 2)
eff <- setEffect(eff, outActX, interaction1 = "xu", parameter = 2)
eff <- includeEffects(eff, altX, simX, inPopX, outActX, inActX, outPopX,
	interaction1 = "sm")
eff <- includeEffects(eff, altX, simX, inPopX, outActX, interaction1 = "drink")
alg <- sienaAlgorithmCreate(nsub = 1, n3 = 60, seed = 777, projname = NULL)
res$mom <- run(eff, alg)

## ML: network reset to the observation in every Metropolis-Hastings step
fr2 <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
dat2 <- sienaDataCreate(fr2, x, xu)
eff2 <- getEffects(dat2)
eff2 <- includeEffects(eff2, inPopX, outActX, altX, simX, interaction1 = "x")
eff2 <- includeEffects(eff2, inPopX, interaction1 = "xu")
alg2 <- sienaAlgorithmCreate(maxlike = TRUE, nsub = 1, n3 = 40, seed = 99,
	projname = NULL)
a2 <- siena07(alg2, data = dat2, effects = eff2, batch = TRUE, silent = TRUE)
res$ml <- list(theta = a2$theta, covtheta = a2$covtheta, sf = a2$sf)

cat("elapsed", round(proc.time()[["elapsed"]] - t0, 2), "s\n")
cat("theta mom:", round(res$mom$theta, 3), "\n")
cat("theta ml :", round(res$ml$theta, 3), "\n")
saveRDS(res, args[2])
