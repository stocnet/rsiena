#/******************************************************************************
# * SIENA: Simulation Investigation for Empirical Network Analysis
# *
# * Web: https://www.stats.ox.ac.uk/~snijders/siena
# *
# * File: simstatsc.r
# *
# * Description: This module contains the code for simulating the process,
# * communicating with C++. Only subsidiary routines used for maximum likelihood
# *****************************************************************************/
##@simstats0c siena07 Simulation Module
simstats0c <- function(z, x, data=NULL, effects=NULL, fromFiniteDiff=FALSE,
                       returnDeps=FALSE, returnChains=FALSE, returnChangeContributions = FALSE,
                       byWave=FALSE, returnDataFrame=FALSE, returnLoglik=FALSE)
{
    ## retrieve stored information
    f <- FRANstore()
    ## browser()
    ## fix up the interface so can call from outside robmon framework
    if (is.null(z$Deriv))
    {
        z$Deriv <- FALSE
    }
    if (is.null(z$Phase))
    {
        z$Phase <- 1 ### nb be aware
    }
    if (fromFiniteDiff)
    {
        returnDeps <- FALSE
    }
    else
    {
        returnDeps <- z$returnDeps
    }
    if (is.null(z$returnActorStatistics))
	{
		z$returnActorStatistics <- FALSE
	}
	if (is.null(z$returnChangeContributions))
	{
		z$returnChangeContributions <- FALSE
	}
    if (is.null(f$seeds))
    {
        seeds <- NULL
    }
    else
    {
        seeds <- f$seeds
    }
    if (is.null(f$randomseed2))
    {
        randomseed2 <- NULL
    }
    else
    {
        if (fromFiniteDiff)
        {
            randomseed2 <- as.integer(f$storedseed)
        }
        else
        {
            randomseed2 <- as.integer(f$randomseed2)
            f$storedseed <- randomseed2
        }
        ## cat(randomseed2, '\n')
    }
	## The possibility to use snow now has been dropped
	## because RSiena requires R >= 2.15.0
	## and snow is superseded.
	## Therefore useStreams was dropped.
	#if (getRversion() < "2.14.0") ##fake this to repeat old results
	#	##	if (TRUE)
	#{
	#	useStreams <- TRUE
	#}
	#else
	#{
	useStreams <- FALSE
	#}
    ## z$int2 is the number of processors if iterating by period, so 1 means
    ## we are not. Now have removed option to parallelize by period
	ans <- .Call(C_forwardModel, PACKAGE=pkgname, z$Deriv, f$pData, seeds,
				 fromFiniteDiff, f$pModel, f$myeffects, z$theta,
				 randomseed2, returnDeps, z$FinDiff.method,
				 !is.null(z$cl) && useStreams, z$addChainToStore,
				  z$returnChains, returnLoglik, 
				  z$returnActorStatistics, z$returnChangeContributions,
                  z$returnDataFrame)
    if (!fromFiniteDiff)
    {
        if (z$FinDiff.method)
            f$seeds <- ans[[3]]
    }
    if (z$Deriv )
    {
        sc <- t(ans[[2]])
    }
    else
    {
        sc <-  NULL
    }
    ntim <- ans[[4]]
    fra <- t(ans[[1]])
    f$randomseed2 <- ans[[5]]#[c(1,4,3,2)]
    FRANstore(f)
    if (returnDeps)
    {
        sims <- ans[[6]]
    }
    else
    {
        sims <- NULL
    }
    if (z$returnChains)
    {
        chain <- ans[[7]]
    }
    else
    {
        chain <- NULL
    }
	if (returnLoglik)
	{
		loglik <- ans[[8]]
	}
	else
	{
		loglik <- NULL
	}
	if(z$returnChangeContributions)
	{	
		changeContributions <- ans[[9]]
	}
	else
	{
		changeContributions <- NULL
	}
	if(z$returnActorStatistics)
	{
		actorStatistics <- ans[[10]]
	}
	else
	{
		actorStatistics <- NULL
	}
    if (returnDeps)
    {
        sims <- nameSimulatedDeps(sims, f)
    }
		 ## browser()
    list(sc = sc, fra = fra, ntim0 = ntim, feasible = TRUE, OK = TRUE,
         sims=sims, f$seeds, chain=chain, loglik=loglik,
		 actorStatistics = actorStatistics, changeContributions = changeContributions)
}

##@simstats0cChunk siena07 Several forward simulations in one call
## Used on cluster workers in phase 3: one clusterCall returns nsims
## simulations instead of one, removing a master-worker round trip (and the
## serialization of z and x) per simulation. Each worker draws from its own
## random number stream in the same order as with nsims separate calls, so
## the results are identical.
simstats0cChunk <- function(z, x, nsims)
{
	lapply(seq_len(nsims), function(i) simstats0c(z, x))
}

##@nameSimulatedDeps siena07 Names of the simulated dependent variables
## sims[[group]][[variable]][[period]], named by group, variable and period
## (periods numbered on through the groups, skipping one between groups).
nameSimulatedDeps <- function(sims, f)
{
	names(sims) <- f$groupNames
	periodNo <- 1
	for (i in seq_along(sims))
	{
		names(sims[[i]]) <- f$depNames
		for (j in seq_along(sims[[i]]))
		{
			periodNos <- periodNo:(periodNo  + length(sims[[i]][[j]]) - 1)
			names(sims[[i]][[j]]) <- periodNos
		}
		periodNo <- periodNos[length(periodNos)] + 2
	}
	sims
}

##@simstatsThreadable siena07 Can forwardModelThreaded be used?
## Only for nbrNodes run as threads (simstatsNodes). Not with the parallel
## testing seed (randomseed2) or on cluster workers; all other options of
## simstats0c are available.
simstatsThreadable <- function(z, randomseed2=NULL)
{
	is.null(randomseed2) && is.null(FRANstore()$randomseed2) && is.null(z$cl)
}

##@simstats0cThreaded siena07 nsims forward simulations in threads
## Returns a list of nsims results, each as from simstats0c (with the same
## options, taken from z). With finite differences (z$FinDiff.method) element
## 7 holds the seeds of the simulation, of class "sienaThreadSeeds"; seeds (a
## list of nsims such seeds) repeats those simulations (fromFiniteDiff).
simstats0cThreaded <- function(z, x, nsims, threads,
	returnDeps=isTRUE(z$returnDeps), returnLoglik=FALSE, seeds=NULL,
	fromFiniteDiff=FALSE)
{
	f <- FRANstore()
	deriv <- if (is.null(z$Deriv)) FALSE else z$Deriv
	returnDeps <- isTRUE(returnDeps) && !fromFiniteDiff
	returnSeeds <- isTRUE(as.logical(z$FinDiff.method)) && !fromFiniteDiff
	returnLoglik <- isTRUE(returnLoglik)
	returnChains <- isTRUE(z$returnChains)
	returnActorStatistics <- isTRUE(z$returnActorStatistics)
	returnChangeContributions <- isTRUE(z$returnChangeContributions)
	if (!is.null(seeds))
	{
		seeds <- lapply(seeds, unclass)
	}
	anss <- .Call(C_forwardModelThreaded, PACKAGE=pkgname,
		as.integer(nsims), as.integer(threads), deriv, f$pData, f$pModel,
		f$myeffects, z$theta, returnDeps, seeds, returnSeeds, returnChains,
		isTRUE(z$returnDataFrame), returnLoglik, returnActorStatistics,
		returnChangeContributions, isTRUE(as.logical(z$addChainToStore)))
	lapply(anss, function(ans)
		list(sc = if (deriv) t(ans[[2]]) else NULL, fra = t(ans[[1]]),
			ntim0 = ans[[3]], feasible = TRUE, OK = TRUE,
			sims = if (returnDeps) nameSimulatedDeps(ans[[4]], f) else NULL,
			if (returnSeeds) structure(ans[[5]], class = "sienaThreadSeeds")
				else NULL,
			chain = if (returnChains) ans[[6]] else NULL,
			loglik = if (returnLoglik) ans[[7]] else NULL,
			actorStatistics = if (returnActorStatistics) ans[[9]] else NULL,
			changeContributions =
				if (returnChangeContributions) ans[[8]] else NULL))
}

##@simstatsNodes siena07 The z$int simulations of one iteration
## With a cluster (z$cl) one simulation on each node, as before. With
## nbrNodes run as threads (z$nodeThreads) the simulations are run here by
## forwardModelThreaded; with finite differences their seeds (element 7) are
## kept for FiniteDifferences. Only with the parallel testing seed are they
## run one after another by simstats0c.
simstatsNodes <- function(z, zsmall, xsmall, nsims=z$int, returnLoglik=FALSE)
{
	if (is.null(z$nodeThreads))
	{
		return(clusterCall(z$cl, simstats0c, zsmall, xsmall))
	}
	if (identical(zsmall$Phase, 2))
	{
		## phase 2 needs no seeds for finite differences
		zsmall$FinDiff.method <- FALSE
	}
	if (simstatsThreadable(zsmall))
	{
		simstats0cThreaded(zsmall, xsmall, nsims, z$nodeThreads,
			returnLoglik=returnLoglik)
	}
	else
	{
		lapply(seq_len(nsims), function(i)
			simstats0c(zsmall, xsmall, returnLoglik=returnLoglik))
	}
}
##@clearData siena07 Finalizer to clear Data object in C++
clearData <- function(pData)
{
    .Call(C_deleteData, PACKAGE=pkgname, pData)
}
##@clearModel siena07 Finalizer to clear Model object in C++
clearModel <- function(pModel)
{
    .Call(C_deleteModel, PACKAGE=pkgname, pModel)
}
