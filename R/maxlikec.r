#/******************************************************************************
# * SIENA: Simulation Investigation for Empirical Network Analysis
# *
# * Web: https://www.stats.ox.ac.uk/~snijders/siena
# *
# * File: maxlikec.r
# *
# * Description: This module contains the code for simulating the process,
# * communicating with C++. For use with maximum likelihood method, so
# * never conditional or from finite differences, or parallel testing.
# *****************************************************************************/
##@maxlikec siena07 ML Simulation Module
maxlikec <- function(z, x, data=NULL, effects=NULL,
                     returnChains=FALSE, byWave=FALSE,
					 returnDataFrame=FALSE,
					 returnLoglik=FALSE)
{
# note: parameter x is not used. Just for consistency with other possibilities for FRAN.
	## With nbrNodes >= 2 run as threads: one iteration, the periods in
	## parallel threads, each continuing its single stored chain (as mlPeriod
	## does). With more nodes than periods (z$mlChainsPerRow, set in robmon),
	## phases 1 and 2 run several chains per period and average them.
	if (mlThreadable(z))
	{
		perRow <- if (isTRUE(z$Phase %in% c(1, 2)) &&
			!isTRUE(as.logical(z$addChainToStore))) z$mlChainsPerRow else NULL
		return(maxlikecThreaded(z, 1L, 1L, init = FALSE,
			returnLoglik = returnLoglik, chainsPerRow = perRow,
			averageScores = identical(z$Phase, 2))[[1]])
	}
    ## retrieve stored information
    f <- FRANstore()
    callGrid <- z$callGrid
    if (nrow(callGrid) == 1)
    {
		theta <- z$theta
        ans <- .Call(C_mlPeriod, PACKAGE=pkgname, z$Deriv, f$pData,
                     f$pModel, f$myeffects, theta,
					 1, 1, z$nrunMH, z$addChainToStore,
                     z$returnDataFrame, z$returnDeps,
                     z$returnChains, returnLoglik)
		ans[[6]] <- list(ans[[6]])
		ans[[7]] <- list(ans[[7]])
		if (z$returnDeps)
		{
			sims <- ans[[12]]
		}
		else
		{
			sims <- 'there are no simulated dependent variables'
		}
	}
    else
    {
		## z$int2 is the number of processors if iterating by period, so 1 means
		## we are not. Can only parallelize by period with maxlike.
        if (z$int2 == 1)
        {
# earlier (before 1.6.14):
#            anss <- apply(cbind(callGrid, 1:nrow(callGrid)),
#						  1, doMLModel, z$Deriv, z$thetaMat,
            anss <- lapply(seq_len(nrow(callGrid)),
						  doMLModel, callGrid, z$Deriv,
                          z$nrunMH, z$addChainToStore,
                          z$returnDataFrame, z$returnDeps,
                          z$returnChains, z$theta, returnLoglik)
        }
        else
        {
            use <- 1:(min(nrow(callGrid), z$int2))
# earlier (before 1.6.14):s
#            anss <- parRapply(z$cl[use], cbind(callGrid, 1:nrow(callGrid)),
#							  doMLModel, z$Deriv, z$thetaMat,
            anss <- clusterApply(z$cl[use], seq_len(nrow(callGrid)), doMLModel, 
							  callGrid,
							  z$Deriv,
                              z$nrunMH, z$addChainToStore,
                              z$returnDataFrame,  z$returnDeps, z$returnChains,
							  z$theta, returnLoglik)
        }
        ## reorganize the anss so it looks like the normal one
        ans <- list()
		ans[[1]] <- sapply(anss, "[[", 1) ## statistics
		ans[[2]] <- NULL ## scores
		ans[[3]] <- NULL ## seeds
		ans[[4]] <- NULL ## ntim
		ans[[5]] <- NULL # randomseed
		if (z$returnChains)
		{
			fff <- lapply(anss, function(x) x[[6]][[1]])
			fff <- split(fff, callGrid[, 1 ]) ## split by group
			ans[[6]] <- fff
		}
		ans[[7]] <- lapply(anss, "[[", 7) ## derivative
		ans[[8]] <- Reduce("+",  lapply(anss, "[[", 8)) ## accepts
		ans[[9]] <- Reduce("+",  lapply(anss, "[[", 9)) ## rejects
		ans[[10]] <- Reduce("+",  lapply(anss, "[[", 10)) ## aborts
		ans[[11]] <- sapply(anss, "[[", 11)
		if (z$returnDeps)
		{
			fff <- lapply(anss, function(x) x[[12]])
			sims <- split(fff, callGrid[, 1 ]) ## split by group
		}
		else
		{
			sims <- 'no simulated dependent variables'
		}
    }
	
    FRANstore(f)

    if (z$Deriv) ## need to reformat the derivatives
    {
        resp <- reformatDerivs(z, f, ans[[7]])
        dff <- resp[[1]]
        dff2 <- resp[[2]]
    }
    else
    {
        dff <- NULL
        dff2 <- NULL
    }
	fra <- -t(ans[[1]]) ##note sign change

	list(fra = fra, ntim0 = NULL, feasible = TRUE, OK = TRUE,
		 sims=sims, dff=dff, dff2=dff2,
		 chain = ans[[6]], accepts=ans[[8]],
		 rejects= ans[[9]], aborts=ans[[10]], loglik=ans[[11]])
}

##@mlThreadable siena07 Can maxlikec use mlChainsThreaded?
## With nbrNodes >= 2 run as threads (z$mlThreads, set in robmon), not with a
## cluster by period.
mlThreadable <- function(z)
{
	!is.null(z$mlThreads) && is.null(z$cl) && isTRUE(z$int2 == 1)
}

##@mlChainsPerRow siena07 Chains per period in ML phases 1 and 2
## With nbrNodes > number of periods (rows of callGrid), the extra nodes run
## extra chains: every period gets nbrNodes %/% rows chains, and the
## nbrNodes %% rows remaining ones go to evenly spaced periods. NULL if every
## period would get one chain (then nothing changes).
mlChainsPerRow <- function(nbrNodes, nRows)
{
	if (nbrNodes <= nRows)
	{
		return(NULL)
	}
	m <- rep(nbrNodes %/% nRows, nRows)
	extra <- nbrNodes %% nRows
	if (extra > 0)
	{
		rowsExtra <- unique(round(seq(1, nRows, length.out = extra)))
		m[rowsExtra] <- m[rowsExtra] + 1L
	}
	as.integer(m)
}

##@mlTrimChains siena07 Keep one stored chain per period before phase 3
## Phases 1 and 2 leave mlChainsPerRow chains per period in the store; phase 3
## starts from the last one, as with one chain per period.
mlTrimChains <- function(z)
{
	if (!is.null(z$mlChainsPerRow))
	{
		f <- FRANstore()
		for (r in which(z$mlChainsPerRow > 1))
		{
			## row r of callGrid is group period r
			.Call(C_clearStoredChains, PACKAGE=pkgname, f$pModel, 1L,
				as.integer(r))
		}
	}
	invisible(NULL)
}

##@maxlikecThreaded siena07 nsims ML iterations in threads
## Iteration b of the call uses chain (b - 1) %% nchains + 1 of each period
## (see mlChainsThreaded); init: start the chains from the stored one.
## Returns a list of nsims results, each as maxlikec(z) returns it; with
## z$addChainToStore the chain of every iteration is stored, as by maxlikec.
## chainsPerRow (phases 1 and 2, see mlChainsPerRow): every iteration runs
## chainsPerRow[r] chains of row r and averages their derivatives and, with
## averageScores (phase 2), their scores; nchains must then be 1.
maxlikecThreaded <- function(z, nsims, nchains, init,
	threads=z$mlThreads, returnLoglik=FALSE, chainsPerRow=NULL,
	averageScores=FALSE)
{
	if (!is.null(chainsPerRow))
	{
		chainsPerRow <- as.integer(chainsPerRow)
	}
	f <- FRANstore()
	callGrid <- z$callGrid
	storage.mode(callGrid) <- "integer"
	returnDeps <- isTRUE(z$returnDeps)
	returnChains <- isTRUE(z$returnChains)
	returnLoglik <- isTRUE(returnLoglik)
	deriv <- isTRUE(z$Deriv)
	res <- .Call(C_mlChainsThreaded, PACKAGE=pkgname, deriv, f$pData,
		f$pModel, f$myeffects, z$theta, callGrid, as.integer(z$nrunMH),
		as.integer(nsims), as.integer(nchains), as.integer(threads),
		isTRUE(init), returnDeps, returnLoglik, returnChains,
		isTRUE(z$returnDataFrame), isTRUE(as.logical(z$addChainToStore)),
		chainsPerRow, isTRUE(averageScores))
	single_call <- nrow(callGrid) == 1
	lapply(seq_len(nsims), function(b)
	{
		if (deriv)
		{
			resp <- reformatDerivs(z, f, res[[2]][[b]])
			dff <- resp[[1]]
			dff2 <- resp[[2]]
		}
		else
		{
			dff <- NULL
			dff2 <- NULL
		}
		if (single_call)
		{
			accepts <- res[[3]][[b]][[1]]
			rejects <- res[[4]][[b]][[1]]
			aborts <- res[[5]][[b]][[1]]
			sims <- if (returnDeps) res[[6]][[b]][[1]] else
				'there are no simulated dependent variables'
			chain <- if (returnChains) list(list(res[[8]][[b]][[1]])) else NULL
			loglik <- if (returnLoglik) res[[7]][[b]][[1]] else 0
		}
		else
		{
			accepts <- Reduce("+", res[[3]][[b]])
			rejects <- Reduce("+", res[[4]][[b]])
			aborts <- Reduce("+", res[[5]][[b]])
			sims <- if (returnDeps) split(res[[6]][[b]], callGrid[, 1]) else
				'no simulated dependent variables'
			chain <- if (returnChains)
				split(as.list(res[[8]][[b]]), callGrid[, 1]) else NULL
			loglik <- if (returnLoglik) res[[7]][[b]] else
				rep(0, nrow(callGrid))
		}
		list(fra = -t(res[[1]][[b]]), ntim0 = NULL, feasible = TRUE, OK = TRUE,
			sims = sims, dff = dff, dff2 = dff2, chain = chain,
			accepts = accepts, rejects = rejects, aborts = aborts,
			loglik = loglik)
	})
}

##@doMLModel Maximum likelihood
doMLModel <- function(x, callGrid, Deriv, nrunMH, addChainToStore,
                      returnDataFrame, returnDeps, returnChains,
					  theta, returnLoglik)
{
# Changed from x = matrix to x = list of integers
    f <- FRANstore()
    .Call(C_mlPeriod, PACKAGE=pkgname, Deriv, f$pData,
          f$pModel, f$myeffects, theta,
		  as.integer(callGrid[x,1]), as.integer(callGrid[x,2]), nrunMH[x],
# earlier:
#          as.integer(x[1]), as.integer(x[2]), nrunMH[x[3]], 
		  addChainToStore,
		  returnDataFrame, returnDeps, returnChains,
		  returnLoglik)
}
##@reformatDerivs Maximum likelihood move this back to inline or internal function
reformatDerivs <- function(z, f, derivList)
{
    ## current format is a list of vectors of the lower? triangle
    ## of the matrix. Need to be put into a symmetric matrix.
    ## Tricky part is getting the rates in the right place!
    ## Note that we do not yet deal with rate effects other than the basic
    ## The sums are formed in base matrices (the S4 Matrix arithmetic per
    ## period and variable was slow) and converted at the end into the same
    ## symmetric Matrix objects as before, with the same values.
    dff <- matrix(0, z$pp, z$pp)
    nPeriods <- length(derivList)
	dff2 <- vector("list", nPeriods)
	if (z$byWave)
	{
		dff2[] <- list(dff)
	}
    for (period in 1:nPeriods)
    {
        dffraw <- derivList[[period]]
        ## start indexes row/col for first effect for the variable
        first_index <- 1
        ## rawsub is subscript in the vector
        rawsub <- 1
        ## f$myeffects is a list of data frames per dependent variable
        ## of selected effects.
        for (i in seq_along(f$myeffects))
        {
            dffPeriod <- matrix(0, nrow=z$pp, ncol=z$pp)
            ## rows is the number of effects for this variable
            rows <- nrow(f$myeffects[[i]])
            ## nRates is the number of rate effects for this variable
            ## at present nRates will be the number of periods.
            nRates <- sum(f$myeffects[[i]]$type == 'rate')
            ## nonRates is the number of rows/cols in the objective function
            ## part of the derivative matrix dff.
            nonRates <- rows - nRates
            ## first put the basic rate for this variable in the right place
            dffPeriod[cbind(first_index:(first_index + nRates -1),
                            first_index:(first_index + nRates - 1))] <-
                                dffraw[rawsub:(rawsub + nRates - 1)]
            ##
            ## now the matrix of objective function effects
            ##
            first_index <- first_index + nRates
            ##
            rawsub <- rawsub + nRates
            ##
            dffPeriod[first_index : (first_index + nonRates - 1 ),
                      first_index : (first_index + nonRates - 1)] <-
                          dffraw[rawsub:(rawsub + nonRates * nonRates - 1)]
            first_index <- first_index + nonRates
            rawsub <- rawsub + nonRates * nonRates
            dffPeriod <- dffPeriod + t(dffPeriod)
            diag(dffPeriod) <- diag(dffPeriod) / 2
			if (z$byWave)
			{
				dff2[[period]] <- dff2[[period]] - dffPeriod
			}
            dff <- dff - dffPeriod
        }
    }
	## One Matrix operation on the zero matrix as before, so that the class
	## (dense or sparse, as Matrix chooses for this size) is that of the old
	## result; 0 - (-m) is m exactly.
	zero <- as(matrix(0, z$pp, z$pp), "symmetricMatrix")
	toMatrix <- function(m) zero - (-m)
	if (z$byWave)
	{
		dff2 <- lapply(dff2, toMatrix)
	}
    list(toMatrix(dff), dff2)
}

##@getProbabilitiesFromC siena07 with maxLike gets loglik from chains in C
## new for rsiena version 1.3.18
# used in getLikelihoods
getProbabilitiesFromC <- function(z, index=1, getScores=FALSE)
{
	## expects maximum likelihood parallelisations
	f <- FRANstore()

	callGrid <- z$callGrid
	## z$int2 is the number of processors if iterating by period, so 1 means
	## we are not. Can only parallelize by period!
	if (nrow(callGrid) == 1)
	{
		theta <- z$thetaMat[1,]
		ans <- .Call(C_getChainProbabilities, PACKAGE = pkgname, f$pData,
					 f$pModel, as.integer(1), as.integer(1),
					 as.integer(index), f$myeffects, theta, getScores)
		anss <- list(ans)
	}
	else
	{
		if (z$int2 == 1 )
		{
			anss <- apply(callGrid, 1,
						  doGetProbabilitiesFromC, z$thetaMat, index, getScores)
		}
		else
		{
			use <- 1:(min(nrow(callGrid), z$int2))
			anss <- parRapply(z$cl[use], callGrid,
							  doGetProbabilitiesFromC, z$thetaMat, index,
							  getScores)
# Perhaps this has to be changed to clusterApply just like above.
		}
	}
	chainProbabilitiesByGroup(z, anss, getScores)
}

##@chainProbabilitiesByGroup siena07 Result of getProbabilitiesFromC
## anss: the results of getChainProbabilities for the rows of z$callGrid.
chainProbabilitiesByGroup <- function(z, anss, getScores)
{
	callGrid <- z$callGrid
	ans <- list()
# It was the following - must be wrong
#	ans[[1]] <- sum(sapply(anss, "[[", 1))
	if (nrow(callGrid) != length(anss))
	{
		stop("Error in getProbabilitiesFromC: nrow(callGrid) = ",
			nrow(callGrid), ", but length(anss) = ", length(anss))
	}
	# Sum the log probabilities for the periods corresponding to each group.
	# Each answer has the log probability (one number), the scores and the
	# derivatives (vectors, so sapply makes a matrix of them).
	logprob <- vapply(anss, function(a) a[[1]], numeric(1))
	ans[[1]] <- vapply(seq_len(z$nGroup),
		function(i) sum(logprob[callGrid[, 1] == i]), numeric(1))
	if (getScores)
	{
		ans[[2]] <- sapply(anss, "[[", 2) # it was rowSums of this
	}
	ans[[3]] <- sapply(anss, "[[", 3)
	ans
}


##@doGetProbabilitiesFromC Maximum likelihood
doGetProbabilitiesFromC <- function(x, thetaMat, index, getScores)
{
# thetaMat <- z$thetaMat # [1,]
# getScores <- TRUE
# x <- c(1,1)
	f <- FRANstore()
	theta <- thetaMat[x[1], ]
#	gcp <-
	.Call(C_getChainProbabilities, PACKAGE = pkgname, f$pData,
		  f$pModel, as.integer(x[1]), as.integer(x[2]),
		  as.integer(index), f$myeffects, theta, getScores)
}


##@getLikelihoods algorithms Get likelihoods from C for stored chains
getLikelihoods <- function(theta, z, getScores=FALSE, iterSequence)
{
	z$thetaMat <- matrix(theta, nrow=1)
	if (z$maxlike || z$nbrNodes == 1)
	{
		if (missing(iterSequence))
		{
			iterSequence <- length(z$lik0) : 1
		}
		if (any(iterSequence < 0))
		{
			stop("Error in getLikelihoods: length(z$lik0) = ", length(z$lik0))
		}
		## With nbrNodes >= 2 run as threads: all stored chains in one call,
		## in threads; the results are the same.
		threads <- max(1L, z$mlThreads, z$nodeThreads)
		if (threads >= 2 && is.null(z$cl) && all(z$callGrid[, 1] == 1))
		{
			f <- FRANstore()
			callGrid <- z$callGrid
			storage.mode(callGrid) <- "integer"
			byIndex <- .Call(C_chainLoglikThreaded, PACKAGE = pkgname, f$pData,
				f$pModel, f$myeffects, z$thetaMat[1, ], callGrid,
				as.integer(iterSequence), getScores, as.integer(threads))
			anss <- lapply(byIndex, function(a)
				chainProbabilitiesByGroup(z, a, getScores))
		}
		else
		{
			anss <-	lapply(iterSequence, function(i, z)
					   getProbabilitiesFromC(z, i, getScores=getScores), z=z)
		}
	}
	else
	{
		stop("getLikelihoods used in different case; look at algorithm.r")
#		if (missing(iterSequence))
#		{
#			blocksize <- ceiling(z$nIter / z$nbrNodes)
#			iterSequence <- blocksize : 1
#			iterSequence <- rep(iterSequence, z$nbrNodes)[1:z$nIter]
#		}
#		anss <- parLapply(z$cl, iterSequence, forwardGetProbabilitiesFromC,
#						z, getScores=getScores)
	}
	# The likelihood is one number per answer; scores and derivatives are
	# vectors, so sapply makes a matrix of them.
	lik <- vapply(anss, function(a) a[[1]], numeric(1))
	sc <- sapply(anss, "[[", 2)
	deriv <- sapply(anss, "[[", 3)
	list(lik=lik, sc=sc, deriv=deriv)
}

