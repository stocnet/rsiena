#/******************************************************************************
# * SIENA: Simulation Investigation for Empirical Network Analysis
# *
# * Web: https://www.stats.ox.ac.uk/~snijders/siena
# *
# * File: set_mcmc.r
# *
# * Description: This module contains the function for creating 
# * an object containing the settings of the mcmc algorithm for multi_siena.
# *
# *****************************************************************************/

##@set_mcmc algorithm definition
set_algorithm_mcmc <- function(nprewarm=50, nwarm=50, nmain=250, nrunMHBatches=20, nImproveMH=0, 
    targetMHProb=0.25,
    nSampVarying=1, nSampConst=1, nSampRates=0,
    priorPrecFactor=1,
    initgainGlobal=0.1, initgainGroupwise = 0.001, delta=1e-10,
    initML=FALSE, 
    incidentalBasicRates=FALSE,
	initfgain=0.2, gamma=0.05,
	adsChains=1, adsGamma=NULL, adsGammaRandom=TRUE,
	initialEstimation=c("global", "groups", "none"))
# Sets details of mcmc algorithm specification
{
	checkWarmMain(nwarm, nmain)
	initialEstimation <- match.arg(initialEstimation)
	algo <- list()
	algo$initialEstimation <- initialEstimation
	algo$nprewarm <- nprewarm
	algo$nwarm <- nwarm
	algo$nmain <- nmain
	algo$nrunMHBatches <- nrunMHBatches
	algo$nImproveMH <- nImproveMH
	algo$targetMHProb <- targetMHProb
	algo$nSampVarying <- nSampVarying
	algo$nSampConst <- nSampConst
	algo$nSampRates <- nSampRates
	algo$priorPrecFactor <- priorPrecFactor
	algo$initgainGlobal <- initgainGlobal
	algo$initgainGroupwise <- initgainGroupwise
	algo$initML <- initML
	algo$incidentalBasicRates <- incidentalBasicRates
	algo$initfgain <- initfgain
	algo$gamma <- gamma
	algo$delta <- delta	
	if (length(adsChains) != 1 || is.na(adsChains) ||
		!(adsChains == 1 || adsChains >= 4))
	{
		stop("adsChains should be 1 (no adaptive direction sampling) or at least 4.")
	}
	if (!is.null(adsGamma) && (length(adsGamma) != 1 || !isTRUE(adsGamma > 0)))
	{
		stop("adsGamma should be NULL or one positive number.")
	}
	algo$adsChains <- as.integer(adsChains)
	algo$adsGamma <- adsGamma
	algo$adsGammaRandom <- isTRUE(adsGammaRandom)
	class(algo) <- "multisienaoptions"
	attr(algo, "version") <- packageDescription(pkgname, fields = "Version")
	algo
}

##@checkWarmMain: nwarm may be 0 (the proposals then come from the
## pre-warming phase and improveMH, as with prevBayes); nmain at least 5
## (the minimum of the manual): the main phase is split at round(nmain/5)
## and round(4*nmain/5), and with nmain < 3 a part would run backwards.
checkWarmMain <- function(nwarm, nmain)
{
	if (!is.numeric(nwarm) || length(nwarm) != 1 || is.na(nwarm) ||
		nwarm < 0 || nwarm != round(nwarm))
	{
		stop("nwarm must be a whole number >= 0.")
	}
	if (!is.numeric(nmain) || length(nmain) != 1 || is.na(nmain) ||
		nmain < 5 || nmain != round(nmain))
	{
		stop("nmain must be a whole number >= 5.")
	}
	invisible(TRUE)
}
