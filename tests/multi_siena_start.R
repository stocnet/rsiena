## multi_siena() with initgainGlobal = 0 and a short warm-up.
library(RSiena)
setwd(tempdir())

mData <- list()
for (i in 1:10)
{
	net <- as_dependent_rsiena(array(c(smallNetworks[[1]],
		smallNetworks[[4*i+1]]), dim = c(5, 5, 2)), allowOnly = FALSE)
	mData[[i]] <- make_data_rsiena(net)
}
multiData <- make_group_rsiena(mData)
eff.p <- make_specification(multiData)
eff.p <- set_effect(eff.p, density, random = TRUE, verbose = FALSE)
eff.p <- set_effect(eff.p, recip, random = TRUE, verbose = FALSE)
eff.p <- set_effect(eff.p, transTrip, random = TRUE, verbose = FALSE)

## initgainGlobal = 0 (no phase 2 in the initial estimation) stopped with
## "object 'startup_model' not found".
## The code that was meant to raise nwarm and nmain to a minimum made
## variables nwarm and nmain in the user's workspace.
if (exists("nwarm", envir = globalenv())) rm("nwarm", envir = globalenv())
if (exists("nmain", envir = globalenv())) rm("nmain", envir = globalenv())
alg_mcmc <- set_algorithm_mcmc(nprewarm = 2, nwarm = 3, nmain = 10,
	nrunMHBatches = 5, nImproveMH = 2, initgainGroupwise = 0,
	initgainGlobal = 0)
fit <- suppressMessages(multi_siena(data = multiData, effects = eff.p,
	control_algo = set_algorithm_saom(seed = 123, prML = 2),
	control_mcmc = alg_mcmc, priorMu = c(1, -1, 0.5, 0.2),
	priorSigma = diag(0.09, 4), priorKappa = 0.09, reductionFactor = 0.1,
	saveFreq = 0, silentstart = TRUE))
stopifnot(inherits(fit, "sienaBayesFit"))
stopifnot(!exists("nwarm", envir = globalenv(), inherits = FALSE),
	!exists("nmain", envir = globalenv(), inherits = FALSE))

## siena_table() puts the between-groups standard deviations in the rows that
## have one and leaves the other rows as they are (it used a logical
## vector as a negative index).
tab <- tempfile(fileext = ".html")
invisible(capture.output(suppressMessages(
	siena_table(fit, type = "html", fileName = tab))))
rows <- grep("^<TR><TD>", readLines(tab), value = TRUE)
lastCell <- sub('.*<TD align="right">([^<]*)</TD></TR>$', "\\1", rows)
sdBetween <- shortBayesResults(fit)$postSdBetween
withSd <- !is.na(sdBetween)
stopifnot(length(lastCell) == length(sdBetween) + 1) # header row first
stopifnot(all(lastCell[-1][!withSd] == "."))
stopifnot(isTRUE(all.equal(as.numeric(lastCell[-1][withSd]),
	round(sdBetween[withSd], 3), tolerance = 1e-3)))

## nmain must be at least 5; nwarm may be 0 (with 1:nwarm, nwarm = 0 ran two
## warming steps and stored into row 0).
stopifnot(inherits(try(set_algorithm_mcmc(nmain = 4), silent = TRUE),
	"try-error"))
stopifnot(inherits(try(set_algorithm_mcmc(nwarm = -1), silent = TRUE),
	"try-error"))
alg0 <- set_algorithm_mcmc(nprewarm = 2, nwarm = 0, nmain = 5,
	nrunMHBatches = 5, nImproveMH = 2, initgainGroupwise = 0,
	initgainGlobal = 0)
fit0 <- suppressMessages(multi_siena(data = multiData, effects = eff.p,
	control_algo = set_algorithm_saom(seed = 123, prML = 2),
	control_mcmc = alg0, priorMu = c(1, -1, 0.5, 0.2),
	priorSigma = diag(0.09, 4), priorKappa = 0.09, reductionFactor = 0.1,
	saveFreq = 0, silentstart = TRUE))
stopifnot(fit0$nwarm == 0, fit0$nmain == 5,
	nrow(fit0$ThinParameters) == 5, !anyNA(fit0$ThinParameters))

## test_parameter() with ndigits in ... (documented; stopped with "object
## 'ndigits' not found"), and the test of linear combinations whose rows have
## names (the sign proportions were all 0).
tp <- test_parameter(fit, ndigits = 2)
stopifnot(nchar(trimws(tp[1, "cred.from"])) <= 6)
A <- matrix(0, 2, 3, dimnames = list(c("a", "b"), NULL))
A[1, 1] <- A[2, 2] <- 1
out <- capture.output(print(test_parameter(fit, A)))
props <- as.numeric(sub(".*<0 |.*>0 ", "",
	grep("^  [<>]0 ", out, value = TRUE)))
stopifnot(length(props) == 4, abs(sum(props) - 1) < 1e-6)

## plotPostMeansMDS() with method 2 or more: squared Euclidean distances
## (it squared the sum of the differences)
pdf(NULL)
mds <- suppressMessages(plotPostMeansMDS(fit, method = 3))
invisible(dev.off())
stopifnot(isTRUE(all.equal(mds$dist, as.matrix(dist(mds$pm))^2,
	check.attributes = FALSE)))

## Without a seed in control_algo, set.seed() before multi_siena() makes the
## run reproducible (the user's .Random.seed was removed). nSampConst = 0 is
## increased to 1, as the message said (it made two steps per iteration:
## for (i2 in 1:0)), so the result is that of nSampConst = 1. Progress output
## (Sigma, "end of warming") is a message, silenced by suppressMessages().
runFit <- function(nSampConst)
{
	set.seed(7)
	suppressMessages(multi_siena(data = multiData, effects = eff.p,
		control_algo = set_algorithm_saom(prML = 2),
		control_mcmc = set_algorithm_mcmc(nprewarm = 2, nwarm = 3, nmain = 6,
			nSampConst = nSampConst),
		priorMu = c(1, -1, 0.5, 0.2), priorSigma = diag(0.09, 4),
		priorKappa = 0.09, reductionFactor = 0.1, saveFreq = 0,
		silentstart = TRUE))
}
out <- capture.output(fitA <- runFit(1))
stopifnot(length(out) == 0)
fitB <- runFit(1)
fitC <- runFit(0)
stopifnot(identical(fitA$ThinParameters, fitB$ThinParameters),
	identical(fitA$ThinParameters, fitC$ThinParameters))

## priorRatesFromData = 0 without priorMu gives the basic rates the prior
## mean 2, as documented (it was set before the rates were known, so that
## the prior mean was 0).
set.seed(3)
fitP <- suppressMessages(multi_siena(data = multiData, effects = eff.p,
	control_algo = set_algorithm_saom(prML = 2),
	control_mcmc = set_algorithm_mcmc(nprewarm = 1, nwarm = 5, nmain = 5,
		initgainGroupwise = 0),
	priorRatesFromData = 0, saveFreq = 0, silentstart = TRUE))
stopifnot(all(fitP$priorMu[fitP$ratesInVarying] == 2),
	all(fitP$priorMu[!fitP$ratesInVarying] == 0))

## multi_glue() of two runs with priorRatesFromData = 1, whose rate priors
## come from the (different) initial estimates, works as with = 2 (it
## stopped: "do not have the same prior").
runPrior1 <- function(seed)
{
	set.seed(seed)
	suppressMessages(multi_siena(data = multiData, effects = eff.p,
		control_algo = set_algorithm_saom(prML = 2),
		control_mcmc = set_algorithm_mcmc(nprewarm = 1, nwarm = 5, nmain = 5,
			initgainGroupwise = 0),
		priorRatesFromData = 1, saveFreq = 0, silentstart = TRUE))
}
fit1 <- runPrior1(11)
fit2 <- runPrior1(12)
glued <- suppressMessages(multi_glue(fit1, fit2))
stopifnot(inherits(glued, "sienaBayesFit"),
	dim(glued$ThinParameters)[1] == dim(fit1$ThinParameters)[1] +
		dim(fit2$ThinParameters)[1])

## protectedInverse() when chol() fails but no eigenvalue is below delta0
## (it stopped with "object 'xinv' not found")
x <- matrix(c(1, 0, 2, 1), 2)
xi <- suppressMessages(RSiena:::protectedInverse(x, 1e-6))
stopifnot(is.matrix(xi), all(is.finite(xi)))

## simulate() of a sienaBayesFit with nsim = 1 (the parameter row was
## dropped to a vector)
sim1 <- suppressMessages(simulate(fit1, data = multiData, nsim = 1,
	groups = 1:2, seed = 5))
stopifnot(length(sim1) == 2, inherits(sim1[[1]], "sienaFit"),
	nrow(sim1[[1]]$sf) == 1)

## multi_siena() with data that is not a siena data object says what it
## needs (one data object is now possible: tests/multi_siena_one.R).
msg <- tryCatch({multi_siena(data = list(1), effects = eff.p); ""},
	error = function(e) conditionMessage(e))
stopifnot(grepl("make_group_rsiena", msg))

## summary() of a sienaBayesFit with nfirst ends the nfirst note with a new
## line (the next sentence followed on the same line).
out <- capture.output(summary(fit1, nfirst = 3))
stopifnot(any(out == "For these results, nwarm is superseded by nfirst = 3."))

## summary() returns the summary object, which prints itself, as summary()
## of other fits (it printed and returned the object invisibly, so that
## assigning it printed as well); nfirst is kept for the print.
out <- capture.output(s <- summary(fit1, nfirst = 3))
stopifnot(length(out) == 0, inherits(s, "summary.sienaBayesFit"))
out <- capture.output(print(s))
stopifnot(any(out == "For these results, nwarm is superseded by nfirst = 3."))
