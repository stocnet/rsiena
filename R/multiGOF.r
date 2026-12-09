##/*****************************************************************************
## * SIENA: Simulation Investigation for Empirical Network Analysis
## *
## * Web: https://www.stats.ox.ac.uk/~snijders/siena
## *
## * File: multiGOF.r
## *
## * Description: This file contains the code to run forward simulations.
## * for sienaBayesFit objects.
## *
## ****************************************************************************/

simulate.sienaBayesFit <- function(object, nsim = 1, seed = NULL, data, 
				groups=seq_along(data), nstart=object$nwarm, nbrNodes=1, ...){
# object is a sienaBayesFit object
# groups is a vector of group numbers
# data the corresponding multigroup data set.
# This function takes groupwise simulated parameter values from object for group g
# and simulates group g in data for these parameters.
# Output is a list of sienaFit objects ans with simulated data,
# to which the number of actors is added as ans$nact.
    if (max(groups) > length(data))
    {
        stop('group numbers should not be larger than number of groups in data')
    }
    if (max(groups) > dim(object$ThinParameters)[2])
    {
        stop('largest group number larger than number of groups in object')
    }
	if (is.null(seed))
	{
		seed <- as.integer(runif(1, 0, .Machine$integer.max))
	}
	nm <- sum(!is.na(object$ThinParameters[,1,1])) - nstart
    if (nsim > nm)
    {
        stop('nsim larger than number of simulated draws in object')
    }
    reff <- object$requestedEffects
    thin <- nm %/% nsim # integer division
#   npar <- dim(object$ThinParameters)[3]
	anslist <- list()
	i <- 0
    flush.console()
	for (g in groups){	
		cat('.')
		if ((i %% 10)==0){
			cat(g,'\n')
		}
		i <- i+1
		xd1 <- data[[g]]
# Project the effects in object down to xd1.
		effs1 <- make_specification(xd1)
		reff[reff$groupName == reff$groupName[1], 'groupName'] <- effs1$groupName[1]
		effs1 <- update_specification(effs1, reff, object$effects)
# Construct matrix of parameter values for simulations
		thetaValues0.g <- object$ThinParameters[nstart + (1:nsim)*thin,g,]
		# (Step 28) only the periods this group has
		keep <- !is.na(bayesGroupSlots(object, g))
		if (!all(keep))
		{
			thetaValues0.g <- matrix(object$ThinParameters[nstart + (1:nsim)*thin,
				g, keep], nsim, sum(keep))
		}
		thetaValues.g <- thetaValues0.g
		sim_algo <- set_algorithm_saom(cond=FALSE, simOnly=TRUE, seed=seed, 
								nsub=0, n3=nsim, thetaValues=thetaValues.g)
		ans <- siena(data=xd1, effects=effs1, control_algo=sim_algo,
          nbrNodes=nbrNodes, batch=TRUE, silent=TRUE, returnDeps=TRUE)
		ans$nact <- length(xd1$nodeSets[[1]])
		anslist[[i]] <- ans
	}
	cat('\n')
    anslist
}


