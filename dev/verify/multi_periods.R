## multi_siena with groups that have different numbers of periods (Step 28:
## latent rates for the periods a group does not have), and with equal
## numbers of periods >= 2 (potential bug 18 fixed).
## Data: the two halves of the s50 actors (25 each); groups 1-3 with waves
## 1, 2, 3 (2 periods), groups 4-6 with waves 1, 2 or 2, 3 (1 period).
## Checks: the run completes (usual algorithm, ADS, prevBayes), the stored
## parameters are NA exactly for the periods a group does not have, the
## latent rates are finite and move, print / summary (all groups) /
## extract_posteriorMeans / shortBayesResults / test_parameter / simulate
## work, the posterior means are plausible (with priorRatesFromData = 1, the
## fallback, the prior variance of a rate comes from the groups having it) (mu of the rate of period 2 is
## close to the mean of the groups that have period 2).
## Usage: Rscript dev/verify/multi_periods.R <lib> [nbrNodes]
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
nodes <- if (length(args) >= 2) as.integer(args[2]) else 1L
library(RSiena, lib.loc = lib)
old <- setwd(tempdir())
on.exit(setwd(old))
ok <- TRUE
check <- function(label, cond)
{
	cat(sprintf("%-66s %s\n", label, if (isTRUE(cond)) "OK" else "FAILED"))
	if (!isTRUE(cond)) ok <<- FALSE
}
set.seed(7)
waves <- list(s501, s502, s503)
mk <- function(h, w, g)
{
	net <- sienaDependent(array(unlist(waves[w])[seq_len(50 * 50 * length(w))],
		dim = c(50, 50, length(w)))[h, h, , drop = FALSE])
	x <- coCovar(round(rnorm(25, g / 3), 2))
	sienaDataCreate(net, x)
}
specs <- list(list(1:25, 1:3), list(26:50, 1:3), list(1:25, 1:3),
	list(26:50, 1:2), list(1:25, 2:3), list(26:50, 2:3))
mData <- lapply(seq_along(specs), function(g)
	mk(specs[[g]][[1]], specs[[g]][[2]], g))
## group 3: the same actors and waves as group 1, with another covariate
multiData <- sienaGroupCreate(mData)
cat("groupPeriods:", attr(multiData, "groupPeriods"), "\n")
eff <- getEffects(multiData)
eff <- setEffect(eff, density, random = TRUE, verbose = FALSE)
eff <- setEffect(eff, recip, random = TRUE, verbose = FALSE)
eff <- setEffect(eff, egoX, interaction1 = "x", verbose = FALSE)
## mu: rate period 1, rate period 2, density, recip
Mu <- c(4, 4, -2, 2)
Sig <- diag(c(1, 1, 0.25, 0.25))
run <- function(data, adsChains = 1, prev = NULL, seed = 1, Mu. = Mu,
	Sig. = Sig)
{
	mcmc <- set_algorithm_mcmc(nprewarm = 5, nwarm = 10, nmain = 40,
		nrunMHBatches = 4, initgainGroupwise = 0, adsChains = adsChains)
	out <- capture.output(z <- multi_siena(data = data, effects =
		getEffects(data) |> setEffect(density, random = TRUE, verbose = FALSE) |>
		setEffect(recip, random = TRUE, verbose = FALSE) |>
		setEffect(egoX, interaction1 = "x", verbose = FALSE),
		control_algo = set_algorithm_saom(prML = 2, seed = seed),
		control_mcmc = mcmc, priorMu = Mu., priorSigma = Sig.,
		priorKappa = 0.1, reductionFactor = 0.1, saveFreq = 0,
		nbrNodes = nodes, prevBayes = prev))
	z
}

## 1 groups with 2 and 1 periods
z <- run(multiData)
check("1: reference group has 2 periods", z$refGroup == 1 && z$anyLatent)
check("1: p1 = 4 (2 rates, density, recip)", z$p1 == 4)
main <- (z$nwarm + 1):(z$nwarm + z$nmain)
rateSlots <- which(!z$generalParametersInGroup)
na2 <- sapply(1:6, function(g) all(is.na(z$ThinParameters[main, g,
	rateSlots[2]])))
check("1: ThinParameters NA for period 2 exactly in groups 4-6",
	identical(na2, c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE)))
check("1: no other NA in ThinParameters",
	!anyNA(z$ThinParameters[main, 1:3, ]) &&
	!anyNA(z$ThinParameters[main, 4:6, -rateSlots[2]]))
check("1: latent rates finite for groups 4-6 only",
	all(is.finite(z$latent[4:6, rateSlots[2]])) &&
	all(is.na(z$latent[1:3, ])))
pm <- colMeans(z$ThinPosteriorMu[main, ])
r2 <- colMeans(z$ThinParameters[main, 1:3, rateSlots[2]])
cat("  posterior mean of mu:", round(pm, 2), "\n")
cat("  posterior means of the period-2 rates of groups 1-3:", round(r2, 2),
	"\n")
check("1: mu of rate 2 within the range of the groups' rates +- 1.5",
	pm[2] > min(r2) - 1.5 && pm[2] < max(r2) + 1.5)
p <- tryCatch(capture.output(print(z)), error = function(e) e)
check("1: print", is.character(p))
s <- tryCatch(capture.output(summary(z, allGroups = TRUE)),
	error = function(e) e)
check("1: summary(allGroups = TRUE)", is.character(s))
epm <- tryCatch(suppressWarnings(extract_posteriorMeans(z, verbose = FALSE)),
	error = function(e) e)
check("1: extract_posteriorMeans: 6 x 4, NA only for rate 2 of groups 4-6",
	is.matrix(epm) && all(dim(epm) == c(6, 4)) &&
	identical(which(is.na(as.matrix(epm))), 10:12))
sb <- tryCatch(capture.output(shortBayesResults(z)), error = function(e) e)
check("1: shortBayesResults", is.character(sb))
tp <- tryCatch(capture.output(test_parameter(z, 2)), error = function(e) e)
check("1: test_parameter", is.character(tp))
sims <- tryCatch(capture.output(sm <- simulate(z, data = multiData,
	groups = c(1, 4), nsim = 3, seed = 1)), error = function(e) e)
check("1: simulate for a group with 2 and one with 1 period",
	is.character(sims) && length(sm) == 2)

## 2 ADS and prevBayes
zA <- run(multiData, adsChains = 4, seed = 2)
check("2: ADS completes", zA$nmain == 4 * 40 && !anyNA(zA$ThinPosteriorMu))
z2 <- run(multiData, prev = z, seed = 3)
check("2: prevBayes completes", !anyNA(z2$ThinPosteriorMu[1:40, ]))
cat("  posterior means of mu: usual", round(pm, 2), "\n",
	"                       ADS  ", round(colMeans(zA$ThinPosteriorMu[
		(zA$nwarm + 1):(zA$nwarm + zA$nmain), ]), 2), "\n",
	"                  prevBayes ", round(colMeans(z2$ThinPosteriorMu[1:40, ]),
		2), "\n")

## 3 all groups with 2 periods (bug 18): the groups' vectors in sampleMuSigma
specs3 <- list(list(1:25, 1:3), list(26:50, 1:3), list(1:25, 1:3),
	list(26:50, 1:3))
d3 <- sienaGroupCreate(lapply(seq_along(specs3), function(g)
	mk(specs3[[g]][[1]], specs3[[g]][[2]], g)))
z3 <- run(d3, seed = 4)
check("3: equal 2 periods: no latent rates", !z3$anyLatent && is.null(z3$latent))
m3 <- (z3$nwarm + 1):(z3$nwarm + z3$nmain)
pm3 <- colMeans(z3$ThinPosteriorMu[m3, ])
r3 <- sapply(1:2, function(k) mean(z3$ThinParameters[m3, , rateSlots[k]]))
cat("  mu of rates:", round(pm3[1:2], 2), " mean of the groups' rates:",
	round(r3, 2), "\n")
check("3: mu of each rate close to the mean of the groups' rates of that period",
	all(abs(pm3[1:2] - r3) < 1))

## 4 network and behaviour, groups with 2 and 1 periods: two dependent
## variables, so the rates of the groups must be paired by variable and
## period (thetaMat is variable-major, ratePositions period-major; bug 19)
mk2 <- function(h, w)
{
	net <- sienaDependent(array(unlist(waves[w])[seq_len(50 * 50 * length(w))],
		dim = c(50, 50, length(w)))[h, h, , drop = FALSE])
	beh <- sienaDependent(s50a[h, w, drop = FALSE], type = "behavior")
	sienaDataCreate(net, beh)
}
d4 <- sienaGroupCreate(lapply(seq_along(specs), function(g)
	mk2(specs[[g]][[1]], specs[[g]][[2]])))
eff4 <- getEffects(d4)
eff4 <- setEffect(eff4, density, random = TRUE, verbose = FALSE)
mcmc4 <- set_algorithm_mcmc(nprewarm = 5, nwarm = 10, nmain = 40,
	nrunMHBatches = 4, initgainGroupwise = 0)
out <- capture.output(z4 <- multi_siena(data = d4, effects = eff4,
	control_algo = set_algorithm_saom(prML = 1, seed = 5),
	control_mcmc = mcmc4, priorMu = c(4, 4, 1, 1, -2),
	priorSigma = diag(c(1, 1, 1, 1, 0.25)), priorKappa = 0.1,
	reductionFactor = 0.1, saveFreq = 0, nbrNodes = nodes))
m4 <- (z4$nwarm + 1):(z4$nwarm + z4$nmain)
rs4 <- which(!z4$generalParametersInGroup)
nm4 <- z4$effectName[rs4]
cat("  rate slots of the reference vector:", nm4, sep = "\n    ")
## the slots with "period 2" in the name are missing for groups 4-6
p2 <- rs4[grepl("period 2", nm4)]
check("4: two period-2 rates (network, behaviour)", length(p2) == 2)
check("4: ThinParameters NA exactly for the period-2 rates of groups 4-6",
	all(is.na(z4$ThinParameters[m4, 4:6, p2])) &&
	!anyNA(z4$ThinParameters[m4, 1:3, ]) &&
	!anyNA(z4$ThinParameters[m4, 4:6, -p2]))
## each group's slots point to its own rate of the same variable and period
## as the reference slot
re4 <- z4$requestedEffects
refc <- z4$groupSlots[[z4$refGroup]]
check("4: the groups' rate slots: same variable and period, own group",
	all(sapply(1:6, function(g) {
		cols <- z4$groupSlots[[g]][rs4]
		ok <- !is.na(cols)
		all(re4$name[cols[ok]] == re4$name[refc[rs4][ok]]) &&
		all(re4$period[cols[ok]] == re4$period[refc[rs4][ok]]) &&
		all(re4$group[cols[ok]] == g)})))
pm4 <- apply(z4$ThinParameters[m4, , rs4], c(2, 3), mean)
colnames(pm4) <- nm4
print(round(pm4, 2))
p4 <- tryCatch(capture.output(print(z4)), error = function(e) e)
check("4: print", is.character(p4))
s4 <- tryCatch(capture.output(summary(z4, allGroups = TRUE)),
	error = function(e) e)
check("4: summary(allGroups = TRUE)", is.character(s4))
e4 <- tryCatch(suppressWarnings(extract_posteriorMeans(z4, verbose = FALSE)),
	error = function(e) e)
check("4: extract_posteriorMeans", is.matrix(e4))
## 5 network and behaviour, all groups with 2 periods (potential bug 19
## fixed in Step 29): averageTheta.last / sdTheta.last / credValues (used by
## print and summary) give each thetaMat rate column the posterior of the
## same dependent variable and period of that group
d5 <- sienaGroupCreate(lapply(seq_along(specs3), function(g)
	mk2(specs3[[g]][[1]], specs3[[g]][[2]])))
eff5 <- setEffect(getEffects(d5), density, random = TRUE, verbose = FALSE)
out <- capture.output(z5 <- multi_siena(data = d5, effects = eff5,
	control_algo = set_algorithm_saom(prML = 1, seed = 6),
	control_mcmc = mcmc4, priorMu = c(4, 4, 1, 1, -2),
	priorSigma = diag(c(1, 1, 1, 1, 0.25)), priorKappa = 0.1,
	reductionFactor = 0.1, saveFreq = 0, nbrNodes = nodes))
m5 <- (z5$nwarm + 1):(z5$nwarm + z5$nmain)
rs5 <- which(!z5$generalParametersInGroup)
at <- RSiena:::averageTheta.last(z5)[[1]]
sdt <- RSiena:::sdTheta.last(z5)
cv <- RSiena:::credValues(z5)
re5 <- z5$requestedEffects
okAll <- TRUE
for (g in 1:4) for (s in rs5)
{
	col <- z5$groupSlots[[g]][s]
	ref <- z5$groupSlots[[z5$refGroup]][s]
	x <- z5$ThinParameters[m5, g, s]
	okAll <- okAll && re5$name[col] == re5$name[ref] &&
		re5$period[col] == re5$period[ref] && re5$group[col] == g &&
		isTRUE(all.equal(at[col], mean(x))) &&
		isTRUE(all.equal(sdt[col], sd(x))) &&
		isTRUE(all.equal(unname(cv[col, 1]), unname(quantile(x, 0.025))))
}
check("5: equal periods, 2 variables: rate columns paired by variable and period",
	okAll)
p5 <- tryCatch(capture.output(print(z5), summary(z5, allGroups = TRUE)),
	error = function(e) e)
check("5: print and summary(allGroups = TRUE)", is.character(p5))
## 6 groups 1 and 2 have fewer periods than the reference group (Step 29: the length
## of priorMu and the prior positions used group 1 / group 2), with a prior
## for eta (summary used a field that did not exist), ADS continued by
## prevBayes (the latent rates are part of the final states), multi_glue
specs6 <- specs[c(4, 5, 1, 2, 6, 3)]
d6 <- sienaGroupCreate(lapply(seq_along(specs6), function(g)
	mk(specs6[[g]][[1]], specs6[[g]][[2]], g)))
run6 <- function(adsChains, prev = NULL, seed)
{
	mcmc <- set_algorithm_mcmc(nprewarm = 5, nwarm = 10, nmain = 30,
		nrunMHBatches = 4, initgainGroupwise = 0, adsChains = adsChains)
	out <- capture.output(z <- multi_siena(data = d6, effects =
		getEffects(d6) |> setEffect(density, random = TRUE, verbose = FALSE) |>
		setEffect(recip, random = TRUE, verbose = FALSE) |>
		setEffect(egoX, interaction1 = "x", verbose = FALSE),
		control_algo = set_algorithm_saom(prML = 2, seed = seed),
		control_mcmc = mcmc, priorMu = Mu, priorSigma = Sig,
		priorSigEta = 1, priorKappa = 0.1, reductionFactor = 0.1,
		saveFreq = 0, nbrNodes = nodes, prevBayes = prev))
	z
}
z6 <- tryCatch(suppressWarnings(run6(4, seed = 7)), error = function(e) e)
check("6: groups 1, 2 with 1 period: runs with priorMu of length 4 (ADS)",
	inherits(z6, "sienaBayesFit"))
if (inherits(z6, "sienaBayesFit"))
{
	check("6: reference group 3", z6$refGroup == 3)
	check("6: prior positions: priorMu kept", isTRUE(all.equal(
		as.vector(z6$priorMu)[3:4], Mu[3:4])))
	check("6: latent rates in the final ADS states",
		all(sapply(z6$adsFinalStates, function(s) !is.null(s$latent))))
	s6 <- tryCatch(capture.output(summary(z6, allGroups = TRUE)),
		error = function(e) e)
	check("6: summary with priorSigEta", is.character(s6) &&
		any(grepl("prior mean and variance", s6)))
	z6b <- tryCatch(suppressWarnings(run6(4, prev = z6, seed = 8)),
		error = function(e) e)
	check("6: ADS continued with prevBayes", inherits(z6b, "sienaBayesFit"))
	g6 <- tryCatch(capture.output(zg <- multi_glue(z6, z6b)),
		error = function(e) e)
	check("6: multi_glue keeps the periods of the groups",
		is.character(g6) && identical(zg$groupSlots, z6$groupSlots) &&
		is.character(capture.output(print(zg))))
}
cat(if (ok) "ALL OK\n" else "SOME CHECKS FAILED\n")
