## multi_siena() starting values: initialEstimation "groups" (siena() for
## each group, or a list of results as prevAns) and "none" (no method of
## moments), and priorSigmaFromPrewarm.
library(RSiena)
setwd(tempdir())

mk <- function(idx, w1, w2, g)
{
	nets <- list(s501, s502, s503)
	net <- as_dependent_rsiena(array(c(nets[[w1]][idx, idx],
		nets[[w2]][idx, idx]), dim = c(25, 25, 2)))
	grp <- suppressWarnings(coCovar(rep(g, 25), centered = FALSE))
	alc <- coCovar(s50a[idx, 1])
	make_data_rsiena(net, grp, alc)
}
mData <- list(mk(1:25, 1, 2, 0), mk(26:50, 1, 2, 1), mk(1:25, 2, 3, 0),
	mk(26:50, 2, 3, 1), mk(c(1:12, 26:38), 1, 2, 1),
	mk(c(13:25, 39:50), 2, 3, 0))
groupDummy <- c(0, 1, 0, 1, 1, 0)
multiData <- make_group_rsiena(mData)
eff <- make_specification(multiData)
eff <- set_effect(eff, density, random = TRUE, verbose = FALSE)
eff <- set_effect(eff, recip, verbose = FALSE)
# grp is constant within the groups: a group-level effect
eff <- set_effect(eff, egoX, covar1 = "grp", verbose = FALSE)
eff <- set_effect(eff, simX, covar1 = "alc", verbose = FALSE)
reqEff <- eff[eff$include, ]

## A covariate that is constant within the group gives change statistics
## proportional to those of the density; others do not.
effs1 <- make_specification(mData[[2]])
effs1 <- set_effect(effs1, list(recip), verbose = FALSE)
effs1 <- set_effect(effs1, egoX, covar1 = "grp", verbose = FALSE)
effs1 <- set_effect(effs1, simX, covar1 = "alc", verbose = FALSE)
sh <- RSiena:::groupLevelShifts(mData[[2]], effs1)
inc1 <- effs1[effs1$include, ]
stopifnot(sh[inc1$shortName == "egoX"] == 1,
	all(is.na(sh[inc1$shortName != "egoX"])))

## initialEstimation = "groups"
alg <- set_algorithm_mcmc(nprewarm = 2, nwarm = 4, nmain = 5,
	nrunMHBatches = 4, initialEstimation = "groups")
stopifnot(alg$initialEstimation == "groups")
set.seed(1)
fitG <- suppressMessages(multi_siena(multiData, eff,
	control_algo = set_algorithm_saom(seed = 1), control_mcmc = alg,
	saveFreq = 0))
ge <- fitG$groupEstimates
stopifnot(inherits(fitG, "sienaBayesFit"), fitG$initialEstimation == "groups",
	nrow(ge$theta) == 6, identical(dim(ge$theta), dim(ge$se)))
dens <- ge$theta[, "net: outdegree (density)"]
recipEst <- ge$theta[, "net: reciprocity"]
# the group-level effect is not estimated in the groups; it starts at the
# difference between the mean densities of the groups with grp 1 and 0
stopifnot(all(is.na(ge$theta[, "net: grp ego"])), !anyNA(dens),
	!anyNA(recipEst))
stopifnot(isTRUE(all.equal(unname(ge$groupLevel),
	mean(dens[groupDummy == 1]) - mean(dens[groupDummy == 0]))))
start <- fitG$initialGlobalEstimates
stopifnot(isTRUE(all.equal(start$initialValue[start$shortName == "egoX"],
	unname(ge$groupLevel))))
# non-varying: the mean of the groups
stopifnot(isTRUE(all.equal(start$initialValue[start$shortName == "recip"],
	mean(recipEst))))
stopifnot(isTRUE(all.equal(ge$summary$mean, unname(round(colMeans(ge$theta),
	3)))))

## a list of siena() results for the groups as prevAns: no new groupwise
## estimations; their estimates are used
fits <- lapply(mData, function(d)
{
	e <- make_specification(d)
	e <- set_effect(e, recip, verbose = FALSE)
	e <- set_effect(e, simX, covar1 = "alc", verbose = FALSE)
	siena(d, effects = e, control_algo = set_algorithm_saom(n3 = 100,
		nsub = 1, seed = 2), batch = TRUE, silent = TRUE)
})
set.seed(2)
fitP <- suppressMessages(multi_siena(multiData, eff,
	control_algo = set_algorithm_saom(seed = 1),
	control_mcmc = set_algorithm_mcmc(nprewarm = 2, nwarm = 4, nmain = 5,
		nrunMHBatches = 4),
	prevAns = fits, saveFreq = 0))
stopifnot(fitP$initialEstimation == "groups",
	isTRUE(all.equal(unname(fitP$groupEstimates$theta[, "net: reciprocity"]),
		vapply(fits, function(f)
			f$theta[f$requestedEffects$shortName == "recip"], 1))))
msg <- tryCatch({multi_siena(multiData, eff, prevAns = fits[1:2]); ""},
	error = function(e) conditionMessage(e))
stopifnot(grepl("list of 6 sienaFit", msg))

## initialEstimation = "none": the initial values of the effects object
set.seed(3)
fitN <- suppressMessages(multi_siena(multiData, eff,
	control_algo = set_algorithm_saom(seed = 1),
	control_mcmc = set_algorithm_mcmc(nprewarm = 2, nwarm = 4, nmain = 5,
		nrunMHBatches = 4, initialEstimation = "none"),
	saveFreq = 0))
stopifnot(inherits(fitN, "sienaBayesFit"), is.null(fitN$groupEstimates),
	isTRUE(all.equal(fitN$initialGlobalEstimates$initialValue,
		reqEff$initialValue)),
	!anyNA(fitN$ThinParameters))
invisible(capture.output(summary(fitN)))

## priorSigmaFromPrewarm: the prior of the varying non-rate parameters from
## the pre-warming phase; the rates keep their prior from the data
set.seed(4)
fitS <- suppressMessages(multi_siena(multiData, eff,
	control_algo = set_algorithm_saom(seed = 1),
	control_mcmc = set_algorithm_mcmc(nprewarm = 3, nwarm = 4, nmain = 5,
		nrunMHBatches = 4, initialEstimation = "none"),
	priorSigmaFromPrewarm = TRUE, saveFreq = 0))
stopifnot(isTRUE(fitS$priorSigmaFromPrewarm),
	isTRUE(all.equal(fitS$priorSigma[fitS$ratesInVarying, fitS$ratesInVarying],
		fitN$priorSigma[fitN$ratesInVarying, fitN$ratesInVarying])),
	fitS$priorSigma[!fitS$ratesInVarying, !fitS$ratesInVarying] != 1)
stopifnot(inherits(tryCatch(multi_siena(multiData, eff,
	priorSigma = diag(2), priorSigmaFromPrewarm = TRUE,
	control_mcmc = set_algorithm_mcmc(nprewarm = 0, nwarm = 0, nmain = 5,
		initialEstimation = "none"), saveFreq = 0),
	warning = function(w) w), "warning"))
