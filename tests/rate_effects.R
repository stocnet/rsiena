## Rate effects against RSiena 1.6.14: covariate-dependent rates (RateX),
## degree-dependent rates (outRate, inRate) and, for a behavior variable, a
## diffusion rate effect (avExposure), method of moments.
## Reference values computed with RSiena 1.6.14 (n3 = 4000, seed 123); on
## Windows x86_64 the current version gives the same values to all printed
## digits, also with n3 = 200. The test allows for other platforms, where a
## last-bit difference of exp() can change a random choice: the targets must
## agree exactly, the mean simulated statistics at fixed parameters within 4
## Monte Carlo standard errors, and the derivatives of the rate parameters
## computed from the scores (the code of the diffusion rate scores was
## changed) within the range of their Monte Carlo variation.
library(RSiena)

net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
beh <- sienaDependent(s50a, type = "behavior")
smoke <- coCovar(s50s[, 1])
dat <- sienaDataCreate(net, beh, smoke)
setValues <- function(eff, values, fix)
{
	inc <- which(eff$include)
	eff$initialValue[inc] <- values
	eff$fix[inc] <- fix
	eff
}
check <- function(eff, values, ref, rateRows)
{
	tg <- RSiena:::getTargets(dat, eff)[, 1]
	stopifnot(isTRUE(all.equal(tg, ref$targets, tolerance = 1e-10)))
	n3 <- 200
	fit <- siena07(sienaAlgorithmCreate(projname = NULL, seed = 123, n3 = n3,
		simOnly = TRUE), data = dat, effects = setValues(eff, values, TRUE),
		batch = TRUE, silent = TRUE)
	se <- ref$sd * sqrt(1 / n3 + 1 / 4000)
	z <- (colMeans(fit$sf) - ref$mean) / se
	stopifnot(all(abs(z) < 4))
	fit2 <- siena07(sienaAlgorithmCreate(projname = NULL, seed = 123, n3 = n3,
		nsub = 0, findiff = FALSE), data = dat,
		effects = setValues(eff, values, FALSE), batch = TRUE, silent = TRUE)
	ratio <- diag(fit2$dfra)[rateRows] / ref$dfra[rateRows]
	stopifnot(all(ratio > 0.5 & ratio < 2))
	invisible(list(z = z, ratio = ratio))
}

## Network: rates of the two periods, RateX, outRate, inRate, density,
## reciprocity, transitive triplets; behavior: two rates, linear, quadratic.
e1 <- includeEffects(getEffects(dat), RateX, type = "rate",
	interaction1 = "smoke")
e1 <- includeEffects(e1, outRate, inRate, type = "rate")
e1 <- includeEffects(e1, transTrip)
ref1 <- list(
	targets = c(115, 0, 309, 334, 19.3, 116, 70, 88, 27, 0, -2/3,
		70.508888888888947),
	mean = c(28.76125, 25.06325, 134.293, 87.53775, -29.71781, -4.3,
		3.014, -138.87325, -0.14, 1.3465, -3.1055, -1.349087),
	sd = c(12.202437, 10.923785, 43.321125, 47.532283, 9.447475, 19.872235,
		18.622366, 31.441467, 4.500829, 4.94217, 7.831648, 12.226518),
	dfra = c(9.7381, 11.9425, 959.2639, 929.3358, 51.2892, 379.8323,
		192.67, 645.1071, 15.267, 11.0268, 59.4804, 144.2326))
check(e1, c(6, 4.5, 0.2, 0.03, 0.02, -2.4, 2.8, 0.25, 1.2, 1.8, 0.3, -0.2),
	ref1, rateRows = 3:5)

## Network: two rates, density, reciprocity; behavior: two rates, outRate,
## avExposure (diffusion), RateX, linear, quadratic, average alter.
e2 <- includeEffects(getEffects(dat), RateX, type = "rate",
	interaction1 = "smoke", name = "beh")
e2 <- includeEffects(e2, outRate, avExposure, type = "rate",
	interaction1 = "net", name = "beh")
e2 <- includeEffects(e2, avAlt, name = "beh", interaction1 = "net")
ref2 <- list(
	targets = c(115, 0, 116, 70, 27, 0, 70, 76.016666666666666,
		-2.259999999999997, -2/3, 70.508888888888947, 31.858622222222216),
	mean = c(-0.0465, -2.84825, 1.71975, 1.145, 5.8105, -0.778, 11.50425,
		13.330346, 6.2709, -5.0405, -12.201487, -12.219131),
	sd = c(9.809837, 8.570944, 14.507406, 13.531177, 4.890866, 4.857429,
		17.965207, 21.868523, 4.926682, 9.515435, 13.277784, 11.95629),
	dfra = c(11.2072, 13.0107, 206.5515, 107.3877, 19.5363, 22.7115,
		223.9146, 331.0339, 16.4636, 65.9126, 145.188, 46.5401))
check(e2, c(5.8, 4.3, -2.35, 2.82, 0.9, 0.8, 0.05, 0.2, 0.2, 0.25, -0.45, 0.8),
	ref2, rateRows = 7:9)
