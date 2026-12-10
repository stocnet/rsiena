##/*****************************************************************************
## * SIENA: Simulation Investigation for Empirical Network Analysis
## *
## * File: get_priors.r
## *
## * Description: get_priors() returns the prior arguments of multi_siena()
## * for an effects object, with their default values, the dimensions that
## * multi_siena() requires, and every element named after its effect.
## ****************************************************************************/

##@priorLabels internal get_priors: one label per row of eff (the included
## effects); allEffects is the whole effects object, in which the components
## of an interaction are looked up (they need not be included themselves).
## dependent variable . shortName [. interaction1] [. interaction2] [. parm]
## [. type unless eval]; basic rates: variable . Rate . period<k>;
## interactions: variable . <label of effect 1>:<label of effect 2>[:...]
priorLabels <- function(eff, allEffects)
{
	effects <- eff
	part <- function(e, i)
	{
		s <- e$shortName[i]
		if (e$interaction1[i] != "") s <- paste(s, e$interaction1[i], sep=".")
		if (e$interaction2[i] != "") s <- paste(s, e$interaction2[i], sep=".")
		if (!is.na(e$parm[i]) && (e$parm[i] != 0))
		{
			s <- paste(s, format(e$parm[i]), sep=".")
		}
		s
	}
	lab <- character(nrow(effects))
	for (i in seq_len(nrow(effects)))
	{
		if (effects$basicRate[i])
		{
			lab[i] <- paste(effects$name[i], "Rate",
				paste0("period", effects$period[i]), sep=".")
			next
		}
		comps <- c(effects$effect1[i], effects$effect2[i], effects$effect3[i])
		comps <- comps[!is.na(comps) & comps > 0]
		if (length(comps) > 0)
		{
			## an interaction: the labels of its component effects
			k <- match(comps, allEffects$effectNumber)
			s <- paste(sapply(k, function(j) part(allEffects, j)), collapse=":")
		}
		else
		{
			s <- part(effects, i)
		}
		if (effects$type[i] != "eval") s <- paste(s, effects$type[i], sep=".")
		lab[i] <- paste(effects$name[i], s, sep=".")
	}
	make.unique(lab)
}

##@get_priors Bayes: the prior arguments of multi_siena(), named and
## with their defaults
get_priors <- function(effects, incidentalBasicRates=FALSE)
{
	if (!inherits(effects, "sienaEffects") && !inherits(effects, "data.frame"))
	{
		stop("effects must be an effects object (getEffects / make_specification).")
	}
	if (is.null(effects$group))
	{
		effects$group <- 1
	}
	## only the included effects (the whole object is kept for the
	## components of interactions, which need not be included)
	allEffects <- effects
	effects <- effects[effects$include, ]
	## as in initializeBayes: the groupwise vector holds the rates of the
	## group with the most rates (the reference group) and the non-rate
	## effects, which occur once (group 1)
	ratesPerGroup <- tapply(effects$basicRate, effects$group, sum)
	refGroup <- as.numeric(names(ratesPerGroup)[which.max(ratesPerGroup)])
	inRef <- (effects$basicRate & (effects$group == refGroup)) |
		((!effects$basicRate) & (effects$group == 1))
	rateFixed <- any(effects$basicRate & effects$fix)
	if (rateFixed && !all(effects$fix[effects$basicRate]))
	{
		stop("Either all, or no rate effects should be fixed.")
	}
	ratesVary <- !(incidentalBasicRates || rateFixed)
	## one group (as multi_siena for one data object): all estimated
	## non-rate effects are varying, there is no eta
	if (length(unique(effects$group)) == 1)
	{
		effects$randomEffects[!effects$basicRate & !effects$fix] <- TRUE
		effects$randomEffects[effects$fix & !effects$basicRate] <- FALSE
	}
	## randomly varying: the rates (unless fixed or incidental) and the
	## random non-rate effects that are not fixed;
	## eta: the non-random non-rate effects that are not fixed
	varying <- inRef & (!effects$fix) &
		((effects$basicRate & ratesVary) |
		((!effects$basicRate) & effects$randomEffects))
	eta <- (!effects$basicRate) & (!effects$randomEffects) & (!effects$fix)
	if (any(effects$fix & effects$randomEffects & !effects$basicRate))
	{
		warning("Fixed effects should not be random; ",
			"multi_siena() will stop.", call.=FALSE)
	}
	lab <- priorLabels(effects, allEffects)
	p1 <- sum(varying)
	priorMu <- ifelse(effects$basicRate[varying], 2, 0)
	names(priorMu) <- lab[varying]
	priorSigma <- diag(p1)
	dimnames(priorSigma) <- list(lab[varying], lab[varying])
	priorMeanEta <- rep(0, sum(eta))
	names(priorMeanEta) <- lab[eta]
	priorSigEta <- rep(NA_real_, sum(eta))
	names(priorSigEta) <- lab[eta]
	list(priorMu=priorMu, priorSigma=priorSigma, priorDf=p1 + 2,
		priorKappa=0, priorMeanEta=priorMeanEta, priorSigEta=priorSigEta,
		priorRatesFromData=if (rateFixed) -1 else 2)
}
