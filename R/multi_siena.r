##/*****************************************************************************
## * SIENA: Simulation Investigation for Empirical Network Analysis
## *
## * Web: https://www.stats.ox.ac.uk/~snijders/siena
## *
## * File: multi_siena.r
## *
## * Description: This file contains the code to run Bayesian simulation.
## * Many functions are defined within others to reduce copying of objects.
## *
## ****************************************************************************/

# see functions trafo, antitrafo, devtrafo; these should be consistent.
# antitrafo is inverse, devtrafo is derivative of trafo.
# These functions also ensure positivity of the basic rate parameters.

##@multi_siena Bayesian fit a Bayesian model, allowing a hierarchical structure
multi_siena <- function(data, effects, control_algo = NULL, control_model = NULL, 
    control_mcmc = NULL,
    priorMu=NULL, priorSigma=NULL, priorDf=NULL, priorKappa=0,
	priorMeanEta=NULL, priorSigEta=NULL,
    priorRatesFromData=2,
    priorSigmaFromPrewarm=FALSE,
    reductionFactor=0.5,
    saveFreq=100,
    storeScores = FALSE,
    storeAll=FALSE, prevAns=NULL, usePrevOnly=TRUE,
    prevBayes=NULL, newProposalFromPrev=(prevBayes$nwarm >= 1),
    silentstart = TRUE,
    nbrNodes=1, clusterType=c("PSOCK", "FORK"),
    getDocumentation=FALSE)
{
	##@createStores internal multi_siena Bayesian set up stores
	createStores <- function()
	{
	   # npar <- length(z$theta)
		numberRows <- nmain * nrunMHBatches
	   # z$candidates <<- array(NA, dim=c(numberRows, z$nGroup, npar))
	   # z$acceptances <<- matrix(NA, nrow=numberRows, ncol=z$nGroup)
		if (storeAll)
		{
			z$acceptances <<- matrix(NA, nrow=numberRows, ncol=z$nGroup)
			z$MHacceptances <<- array(NA, dim=c(numberRows, z$nGroup,
									 z$nDependentVariables, 10))
			z$MHrejections <<- array(NA, dim=c(numberRows, z$nGroup,
									 z$nDependentVariables, 10))
			z$MHproportions <<- array(NA, dim=c(numberRows, z$nGroup,
									 z$nDependentVariables, 10))
			z$StorePosteriorMu <<- matrix(0, nrow=numberRows, ncol=z$p1)
			z$StorePosteriorEta <<- matrix(0, nrow=numberRows, ncol=z$p2)
			z$StorePosteriorSigma <<-
					array( NA, dim=c(numberRows, z$p1, z$p1) )
		}
		# additional thinned stores
		z$ThinPosteriorMu <<- matrix(NA, nrow=nwarm+nmain, ncol=z$p1)
		z$ThinPosteriorEta <<- matrix(NA, nrow=nwarm+nmain, ncol=z$p2)
		z$ThinPosteriorSigma <<-
					array( NA, dim=c(nwarm+nmain, z$p1, z$p1) )
		z$ThinParameters <<- array(NA,
						dim=c(nwarm+nmain, z$nGroup, z$TruNumParsPlus),
						dimnames=list(NULL, NULL, getNames(z)))
		z$ThinBayesAcceptances <<-
						matrix(NA, nrow=nwarm+nmain, ncol=z$nGroup+2)
		z$sumBasicRates <<- matrix(0, nrow=z$nGroup, ncol=sum(z$basicRate))
		if (z$incidentalBasicRates)
		{
			z$ThinScores <<- matrix(NA, nrow=nwarm+nmain, ncol=sum(z$basicRate))
		}
		if (storeScores)
		{
			z$ThinnedScores <<- matrix(NA, nrow=nwarm+nmain, ncol=sum(!z$basicRate))
		}
	} # end createStores

	##@storeData internal multi_siena; put data in stores
	storeData <- function()
	{
		first_row <- z$sub + 1
		nrun <- ncol(zm$accepts)
		last_row <- first_row + nrun - 1
		if (storeAll)
		{
			z$acceptances[first_row:last_row, ] <<- zm$accepts
			z$StorePosteriorMu[first_row:last_row, ] <<- zm$posteriorMu
			z$StorePosteriorEta[first_row:last_row, ] <<- zm$posteriorEta
			z$StorePosteriorSigma[first_row:last_row, , ] <<-  zm$PosteriorSigma
		}
		# Also store a thinned version of the process,
		# containing only the final values in the main steps:
		z$ThinPosteriorMu[z$iimain, ] <<- zm$posteriorMu[nrun,]
		z$ThinPosteriorEta[z$iimain, ] <<- zm$posteriorEta[nrun,]
		z$ThinPosteriorSigma[z$iimain, , ] <<-	zm$PosteriorSigma[nrun,,]
		z$ThinBayesAcceptances[z$iimain, ] <<- zm$BayesAcceptances
		if ((z$incidentalBasicRates) & (!is.null(zm$thescores)))
		{
			z$ThinScores[z$iimain, ] <<- zm$thescores
		}
		for (group in 1:z$nGroup)
		{
			# Drop those elements of the parameters array
			# that are NA because for a given group they refer
			# to rate parameters of other groups.
			# (Step 28: in the elements of the reference group; NA for a
			# period the group does not have)
			z$ThinParameters[z$iimain, group, ] <<-
					z$thetaMat[group, bayesGroupSlots(z, group)]
		}
		if (storeAll)
		{
			z$MHacceptances[first_row:last_row, , , ] <<- zm$MHaccepts
			z$MHrejections[first_row:last_row, , , ] <<- zm$MHrejects
			z$MHproportions[first_row:last_row, , , ] <<- zm$MHaccepts /
				(zm$MHaccepts + zm$MHrejects)
		}
# Dimension of the following wrong for more than 2 waves:
#		z$ThinEtaScores[z$iimain, ,] <<-
#				t(zm$ans.last$fra)[z$set2,,drop=FALSE]
#		z$ThinEtaHessian[z$iimain, ,] <<-
#				as.double(zm$ans.last$dff[z$set2,z$set2,drop=FALSE])
		if (z$adsChains > 1)
		{
			nNew <- z$adsProposals - adsProposalsStored
			if (nNew > 0)
			{
				acc <- (z$adsAccepts - adsAcceptsStored) / nNew
				z$adsThinAcceptance[z$iimain, ] <<-
					c(mean(acc[, 1:z$nGroup]), mean(acc[, z$nGroup + 1]))
			}
			adsAcceptsStored <<- z$adsAccepts
			adsProposalsStored <<- z$adsProposals
			for (k in 1:z$adsChains)
			{
				s <- adsState[[k]]
				z$adsThinPosteriorMu[z$iimain, , k] <<- s$zm$posteriorMu[nrun, ]
				z$adsThinPosteriorEta[z$iimain, , k] <<- s$zm$posteriorEta[nrun, ]
				z$adsThinBayesAcceptances[z$iimain, , k] <<- s$zm$BayesAcceptances
				z$adsThinPosteriorSigma[z$iimain, , , k] <<-
					s$zm$PosteriorSigma[nrun, , ]
				for (group in 1:z$nGroup)
				{
					z$adsThinParameters[z$iimain, group, , k] <<-
						s$z$thetaMat[group, bayesGroupSlots(z, group)]
				}
			}
		}
		z$sub <<- z$sub + nrun
	} # end storeData

	##@byM internal multi_siena; for output of vector to screen in nice lines
	byM <- function(x,M=10)
	{
		m <- length(x)
		m1 <- ceiling(m/M)
		for (i in (1:m1))
		{
			sienaMessage(sprintf("%10.3f", x[((i-1)*M+1):min(m, i*M)]), "\n")
		}
		x
	}

	##@improveMH internal multi_siena; find scale factors
	improveMH <- function(tiny=1.0e-15, totruns=100, target=targetMHProb,
					maxiter=20, tolerance=totruns/20, getDocumentation=FALSE)
	{
	# A rough stochastic approximation algorithm.
	# Steps when at least two iterations of "totruns" runs resulted,
	# for each coordinate of actual, in "desired" acceptances
	# with a tolerance of "tolerance".
		if (getDocumentation)
		{
			tt <- getInternals()
			return(tt)
		}
		if (totruns <= 0)
		{
		  sienaMessage('no fine tuning t.\n')
		  flush.console()
		}
        else
		{
			if (length(target) == 1)
			{
				desired <- target*totruns
			}
			else
			{
				desired <- c(rep(trunc(target[1]*totruns), z$nGroup),
							rep(trunc(target[2]*totruns), 2))
			}
			iter <- 0
			nearGoal <- rep(FALSE, z$nGroup+2)
			farFromGoal <- rep(TRUE, z$nGroup+2)
			pastSuccesses <- rep(0, z$nGroup+2)
			groups <- c(rep(TRUE, z$nGroup), FALSE, FALSE)
			sienaMessage('improveMH\n')
			sienaMessage('Desired acceptances', desired, '.\n')
			repeat
			{
				iter <- iter + 1
				MCMCcycle(nrunMH=totruns, nSampVar=1, nSampCons=1,
								nSampRate=0, change=FALSE, bgain=-1)
				actual <- zm$BayesAcceptances
				## actual is a vector of the expected number of acceptances by group
				## and for the non-varying parameters, in the MH change of
				## parameters out of nrunMHBatches trials
				if (!(any(z$set2) ))
				{
					actual[(z$nGroup+1) : (z$nGroup+2)] <- desired
				}
				if (any(is.na(actual)))
				{
					## this happened in mulev_gof_F5.R
					stop("The acceptance rates of the Metropolis-Hastings ",
						"steps could not be computed (elements ",
						paste(which(is.na(actual)), collapse = ", "),
						"; the last two are for the parameters that do not ",
						"vary between groups). This is probably because of ",
						"highly correlated random effects.", call. = FALSE)
				}
				# if nearGoal (already at the previous step),
				# replace actual by exponentially weighted moving average of actual
				actual <- ifelse(nearGoal, (actual + actual.previous)/2, actual)
				# now update nearGoal
				nearGoal <- ifelse((abs(actual - desired) < tolerance),
									TRUE, nearGoal)
				farFromGoal <- ifelse((abs(actual - desired) < 2*tolerance),
									FALSE, farFromGoal)
				farMult <- ifelse(actual > desired, 2, 0.5)
				farMult <- ifelse(actual > 5*desired, 5, farMult)
				farMult <- ifelse(5*actual < desired, 0.2, farMult)
				actual.previous <- actual
				pastSuccesses <- ifelse(abs(actual - desired) <= tolerance,
									pastSuccesses+1, pastSuccesses)
	# The calculation of the update:
				multiplier <- ifelse(farFromGoal, farMult,
									1 + (actual - desired)/
									(sqrt(sqrt(iter)*desired*(totruns - desired))))
				multiplier <- pmin(pmax(multiplier, 0.1), 10)
				z$scaleFactors <<-
					z$scaleFactors * multiplier[groups]
				z$scaleFactor0 <<-
					z$scaleFactor0 * multiplier[z$nGroup+1]
				z$scaleFactorEta <<-
					z$scaleFactorEta * multiplier[z$nGroup+2]
				if (any(is.na(z$scaleFactors)))
				{
					stop("The scale factors of the Metropolis-Hastings steps ",
						"became NA for groups ",
						paste(which(is.na(z$scaleFactors)), collapse = ", "),
						" while they were tuned (improveMH).", call. = FALSE)
				}
				sienaMessage('\n',iter, '.        ', sprintf("%6.1f", actual),
						'\n multipliers  ', sprintf("%6.4f", multiplier),
						'\n scaleFactors ', sprintf("%6.4f", z$scaleFactors),
						sprintf("%6.4f", z$scaleFactor0),
						sprintf("%6.4f", z$scaleFactorEta),'\n')

				flush.console()
				if ((min(pastSuccesses) >= 2) || (iter == maxiter))
				{
					break
				}
				if (any(z$scaleFactors < tiny))
				{
					message('tiny: ', which(z$scaleFactors < tiny))
					message('This is a problem: scaleFactors too small.')
					message('Try a model with fewer randomly varying effects.')
					stop('Tiny scaleFactors.')
				}
			}

			sienaMessage('fine tuning took ', iter, ' iterations.\n')
			z$nImproveIters <<- c(z$nImproveIters, iter)
			flush.console()
		}
	} # end improveMH


	##@MCMCcycle internal multi_siena; some loops of
	## (MH steps and sample parameters)
	MCMCcycle <- function(nrunMH, nSampVar, nSampCons, nSampRate,
							change=TRUE, bgain)
	{
	# is for the storage in the object produced
	# and for its by-effects on the MCMC state:
	# thetaMat, muTemp, sigmaTemp
		if (change && !is.null(adsState))
		{
			# adaptive direction sampling: the population of chains
			# (from adsStart, after the first improveMH)
			return(MCMCcycleADS(nrunMH, nSampVar, nSampCons, nSampRate, bgain))
		}
		startCycle(nrunMH)
		for (i in 1:nrunMH)
		{
		# This is the hot loop.
			if (i%%10 == 0)
			{
				sienaMessage(".") # show something is happening
				flush.console()
			}
			cycleIteration(i, nSampVar, nSampCons, nSampRate, change, bgain)
		}
		endCycle(nrunMH)
	#if(change)
	#{
	#cat('\n mcmcc \n', print(z$thetaMat), '\n')
	#browser()
	#}
	#zm
	} # end MCMCcycle

	##@startCycle internal multi_siena; the stores of one MCMCcycle
	startCycle <- function(nrunMH)
	{
		zm <<- list()
		zm$accepts <<- matrix(NA, nrow=z$nGroup, nrunMH)
		# (acceptsEta was assigned with <<-, which put a copy in the user's
		# global environment; only the local copy was used)
		zm$acceptsEta <<- rep(NA, nrunMH)
		zm$MHaccepts <<- array(NA, dim=c(nrunMH, z$nGroup,
							  z$nDependentVariables, 10))
		zm$MHrejects <<- array(NA, dim=c(nrunMH, z$nGroup,
							  z$nDependentVariables, 10))
		zm$MHaborts <<- array(NA, dim=c(nrunMH, z$nGroup,
							 z$nDependentVariables, 10))
		zm$posteriorMu <<- matrix(0, nrow=nrunMH, ncol=z$p1)
		zm$posteriorEta <<- matrix(0, nrow=nrunMH, ncol=z$p2)
		zm$PosteriorSigma <<- array( NA, dim=c(nrunMH, z$p1, z$p1))
		zm$BayesAcceptances <<- rep(NA, z$nGroup+2)
		zsmall <<- makeZsmall(z)
	}

	##@cycleIteration internal multi_siena; one iteration of MCMCcycle
	cycleIteration <- function(i, nSampVar, nSampCons, nSampRate, change,
								bgain, ans=NULL)
	{
#	# sample MH steps in the network chain:
		# Only the acceptance counts of these steps are used; earlier they
		# were done by z$FRAN (maxlikec), which also computed scores, and
		# in the last run derivatives and log likelihoods, all unused.
		# (ans given: the steps were made for all chains of the population
		# at once, see MCMCcycleADS.)
		if (is.null(ans))
		{
			# The chains are simulated with the current parameters. (Before,
			# zsmall$thetaMat was that of the start of the cycle: potential
			# bug 12, fixed in Step 27.)
			zsmall$thetaMat <<- z$thetaMat
			ans <- bayesChainSteps(zsmall)
		}
		# The chains have changed: no stored log likelihoods.
		logpCache <<- NULL
		if (z$p1 > 0)
		{
#		# sample the group-level parameters:
			# First prepare eigenvalues and inverse of SigmaTemp
			# for use in dmvnorm2 in sampleVaryingParameters
			z$SigmaTemp <<- correctMatrix(z$SigmaTemp, z$delta)
			z$SigmaTemp.evs <<-
				eigen(z$SigmaTemp, symmetric=TRUE, only.values=TRUE)$values
			if (inherits(try(z$SigmaTemp.inv <<- chol2inv(chol(z$SigmaTemp)),
				silent=TRUE), "try-error"))
			{ # practically impossible given correctMatrix
				message('Covariance matrix z$SigmaTemp is non-invertible;')
				if (nmain <= z$p1 + 2)
				{
					message('this may be because nmain is too small;')
				}
				message('or perhaps the model is not identified; please check.')
				stop('Inversion error in Cholesky decomposition.')
			}

			for (i2 in 1:nSampVar)
			{
				mcmcc.accept <- sampleVaryingParameters(change, bgain)
			}
		# extra sampling of basic rate parameters:
			if (nSampRate >= 1)
			{
				for (i2 in 1:nSampRate)
				{
					sampleVaryingParameters(change, bgain, onlyRates=TRUE)
				}
			}
		}
		if (any(z$set2))
		{
			for (i2 in 1:nSampCons)
			{
				sampleConstantParameters(change)
			}
		}
		else
		{
			z$acceptEta <<- 2*targetMHProb
	# 0.5 is twice the target probability of acceptance in improveMH,
	# and signifies in improveMH that nothing is to be done
	# with respect to z$scaleFactor0 and z$scaleFactorEta.
	# The "twice" is because
	# the two methods for proposing eta are used in alternation,
	# so only half the number of runs is used.
		}
		# shift of mu and the varying parameters of all groups together
		if (shiftPossible())
		{
			sampleShift(change)
		}
		if (change)
		{
			# adaptation of the scale factors (warming), and draws for the
			# proposal covariance matrices (first half of the warming)
			adaptScaleFactors()
			collectDraws()
		}
	# update grand means muTemp and covariance SigmaTemp
	# do we need to check that there are more than one group?
		if ( z$nGroup > 1)
		{
			# sample the global parameters:
			sampleMuSigma()
			# (Step 28) the latent rates of groups with fewer periods
			sampleLatent()
			zm$posteriorMu[i, ] <<- z$muTemp
			zm$posteriorEta[i,] <<- z$thetaMat[1,z$set2]
			zm$PosteriorSigma[i, ,] <<- z$SigmaTemp
		}
		else
		{
			# One group: the posterior of the parameters themselves; stored
			# where the global mean parameters are stored for several groups.
			# (Nothing was stored: all zero.)
			zm$posteriorMu[i, ] <<- oneGroupParameters()
			zm$posteriorEta[i,] <<- z$thetaMat[1,z$set2]
			zm$PosteriorSigma[i, ,] <<- z$SigmaTemp
		}
		zm$accepts[, i] <<- mcmcc.accept
		zm$acceptsEta[i] <<- z$acceptEta
		zm$MHaccepts[i, , , ] <<-
			t(do.call(cbind,
				  tapply(ans$accepts, factor(z$callGrid[, 1]),
						 function(x)Reduce("+", x))))
		zm$MHrejects[i, , , ] <<-
			t(do.call(cbind, tapply(ans$rejects, factor(z$callGrid[, 1]),
								function(x)Reduce("+", x))))
		zm$MHaborts[i, , , ] <<- t(do.call(cbind,
								tapply(ans$aborts,
										factor(z$callGrid[, 1]),
										function(x)Reduce("+", x))))
		zm$ans.last <<- ans
	}

	##@endCycle internal multi_siena; acceptances of one MCMCcycle
	endCycle <- function(nrunMH)
	{
		etaAcceptances0 <- sum(zm$acceptsEta[2*(1:(nrunMH %/% 2))])
		etaAcceptances1 <- sum(zm$acceptsEta[2*(1:(nrunMH %/% 2))-1])
		zm$BayesAcceptances <<- c(rowSums(zm$accepts),
				etaAcceptances0, etaAcceptances1)
	}

	## Adaptive direction sampling (control_mcmc$adsChains = K >= 4).
	## A population of K chains, each with its own parameters (thetaMat,
	## muTemp, SigmaTemp), scale factors and ML chains (augmented data, the
	## chain store slot z$adsMember). Every iteration each member makes the
	## usual steps (MH steps of its ML chains, random walk proposals for the
	## varying and constant parameters, Gibbs step for mu and Sigma), with the
	## parameters it has at that moment; then each member makes a differential
	## evolution proposal (ter Braak 2006; Bergm's adaptive direction
	## sampling) for the varying parameters of every group and for eta:
	##   theta' = theta + gamma * (theta_a - theta_b) + e,
	## with a and b two different members of the other half of the population
	## (the halves are updated in turn, as in Bergm, so that the members used
	## for the direction are not changed while it is used) and e a small
	## normal perturbation (variance adsNoise times the random walk proposal).
	## Each member's step leaves its own posterior invariant, so every member
	## is a chain for the posterior, and the members can be compared to judge
	## convergence (R-hat). The results (ThinParameters, ...) are those of all
	## members together (adsStack); z$adsThinPosteriorMu, ... by member.
	adsFields <- c("thetaMat", "muTemp", "SigmaTemp", "scaleFactors",
		"scaleFactor0", "scaleFactorEta", "acceptEta", "scaleFactorShift",
		"adaptSteps", "latent")
	adsNoise <- 0.01

	##@adsSave internal multi_siena; store the state of member k
	adsSave <- function(k)
	{
		adsState[[k]] <<- list(z=z[adsFields], zm=zm, logpCache=logpCache)
	}

	##@adsLoad internal multi_siena; make member k the current state
	adsLoad <- function(k)
	{
		s <- adsState[[k]]
		for (nm in adsFields)
		{
			z[[nm]] <<- s$z[[nm]]
		}
		zm <<- s$zm
		logpCache <<- s$logpCache
		z$adsMember <<- k - 1L
	}

	##@adsStart internal multi_siena; create the population: copies of the
	## ML chains for every member, and somewhat overdispersed starting
	## parameters: normal perturbations with the covariance matrices of the
	## random walk proposals as tuned by the first improveMH
	## (scaleFactors * proposalCov, scaleFactorEta * proposalC0eta), about
	## one posterior standard deviation; mu and Sigma then drawn given the
	## perturbed parameters. (The covariance matrices of the initial
	## groupwise estimates themselves, proposalCov, gave 1-2 posterior sd for
	## groups of 25 actors and up to 4.6 for groups of 5 actors, too far:
	## those members started far off, and Sigma was inflated.)
	adsStart <- function(groupCov=NULL, etaCov=NULL, prevStates=NULL)
	{
		K <- z$adsChains
		f <- FRANstore()
		callGrid <- z$callGrid
		storage.mode(callGrid) <- "integer"
		.Call(C_bayesCopyChains, PACKAGE=pkgname, f$pData, f$pModel,
			callGrid, K - 1L)
		adsState <<- vector("list", K)
		# the starting parameters of the members
		z$adsStartThetaMat <<- list(z$thetaMat)
		z$adsMember <<- 0L
		adsSave(1)
		for (k in 2:K)
		{
			adsLoad(1)
			z$adsMember <<- k - 1L
			logpCache <<- NULL
			if (k <= length(prevStates))
			{
				# continue chain k of an earlier population (prevBayes)
				for (nm in names(prevStates[[k]]))
				{
					z[[nm]] <<- prevStates[[k]][[nm]]
				}
				adsSave(k)
				z$adsStartThetaMat[[k]] <<- z$thetaMat
				next
			}
			# perturbation in the proposal coordinates (log for the rates,
			# which therefore stay positive)
			thetaNew <- z$thetaMat
			for (i in 1:z$nGroup)
			{
				tmp <- thetaNew[i, z$set1]
				use <- !is.na(tmp)
				R <- if (is.null(groupCov)) z$proposalChol[[i]] else
					cholSafe(groupCov[[i]])
				d <- rmvnormChol(R, if (is.null(groupCov)) z$scaleFactors[i] else 1)
				tmp[use] <- moveCoordinates(tmp[use], d,
					rateMaskOf(use, length(d)))$x
				thetaNew[i, z$set1] <- tmp
			}
			if (any(z$set2))
			{
				R <- if (is.null(etaCov)) z$proposalC0etaChol else
					cholSafe(etaCov)
				thetaNew[, z$set2] <- thetaNew[, z$set2] + matrix(
					rmvnormChol(R, if (is.null(etaCov)) z$scaleFactorEta else 1),
					z$nGroup, z$p2, byrow=TRUE)
			}
			z$thetaMat <<- thetaNew
			if (z$nGroup > 1)
			{
				sampleMuSigma()
			}
			adsSave(k)
			z$adsStartThetaMat[[k]] <<- thetaNew
		}
		adsLoad(1)
		nIter <- nwarm + nmain
		z$adsThinPosteriorMu <<- array(NA, dim=c(nIter, z$p1, K))
		z$adsThinPosteriorEta <<- array(NA, dim=c(nIter, z$p2, K))
		z$adsThinPosteriorSigma <<- array(NA, dim=c(nIter, z$p1, z$p1, K))
		z$adsThinBayesAcceptances <<- array(NA, dim=c(nIter, z$nGroup + 2, K))
		z$adsThinParameters <<- array(NA,
			dim=c(nIter, z$nGroup, z$TruNumParsPlus, K),
			dimnames=list(NULL, NULL, getNames(z), NULL))
		# numbers of accepted differential evolution proposals:
		# per member, for the varying parameters of each group, and for eta
		z$adsAccepts <<- matrix(0, K, z$nGroup + 1)
		z$adsProposals <<- 0
		# acceptance proportions of the differential evolution proposals in
		# each stored iteration (varying parameters, eta), averaged over the
		# members: low while the members are far apart (far from the
		# stationary region, long steps), so they show convergence
		z$adsThinAcceptance <<- matrix(NA, nIter, 2,
			dimnames=list(NULL, c("varying", "eta")))
		adsAcceptsStored <<- z$adsAccepts
		adsProposalsStored <<- 0
		# gamma = factor * 2.38/sqrt(2d); with adsGamma = NULL the factors
		# (varying parameters, eta) are adapted during the warming phase
		# (as Bergm: log factor += (acceptance - target)/(n+1)^0.6), towards
		# targetMHProb, and fixed afterwards, so that the main phase is a
		# Markov chain with fixed proposals
		z$adsGammaFactor <<- c(1, 1)
		adsAdapting <<- is.null(z$adsGammaValue)
		adsAdaptSteps <<- 0
	}

	##@adsStack internal multi_siena; the results of all chains together:
	## ThinParameters, ThinPosteriorMu, ThinPosteriorEta, ThinPosteriorSigma,
	## ThinBayesAcceptances get the warming iterations of the first chain,
	## followed by the main phase of chain 1, of chain 2, ..., of chain K
	## (nmain becomes K * nmain), so that posterior means, standard deviations
	## and quantiles are over all iterations of all chains.
	adsStack <- function()
	{
		K <- z$adsChains
		nw <- nwarm
		nm <- nmain
		stackRows <- function(a)
		{
			d <- dim(a)
			nd <- length(d)
			dn <- if (is.null(dimnames(a))) NULL else
				c(list(NULL), dimnames(a)[-c(1, nd)])
			out <- array(NA_real_, dim=c(nw + K*nm, d[-c(1, nd)]), dimnames=dn)
			blank <- rep(list(TRUE), nd - 2)
			put <- function(out, rowsOut, rowsIn, k)
			{
				v <- do.call("[", c(list(a, rowsIn), blank, list(k, drop=FALSE)))
				do.call("[<-", c(list(out, rowsOut), blank, list(value=v)))
			}
			if (nw > 0)
			{
				out <- put(out, seq_len(nw), seq_len(nw), 1)
			}
			for (k in 1:K)
			{
				out <- put(out, nw + (k-1)*nm + seq_len(nm), nw + seq_len(nm), k)
			}
			out
		}
		z$ThinParameters <<- stackRows(z$adsThinParameters)
		z$ThinPosteriorMu <<- stackRows(z$adsThinPosteriorMu)
		z$ThinPosteriorEta <<- stackRows(z$adsThinPosteriorEta)
		z$ThinPosteriorSigma <<- stackRows(z$adsThinPosteriorSigma)
		z$ThinBayesAcceptances <<- stackRows(z$adsThinBayesAcceptances)
		z$adsNmainPerChain <<- nm
		z$nmain <<- K * nm
	}

	##@adsTuned internal multi_siena; after improveMH: all members get the
	## scale factors of member 1
	adsTuned <- function(copy=TRUE)
	{
		adsSave(1)
		# end of the adaptation of gamma (after the warming phase)
		adsAdapting <<- FALSE
		# (without improveMH each chain keeps its own adapted scale factors)
		if (!copy)
		{
			return(invisible(NULL))
		}
		for (k in 2:z$adsChains)
		{
			for (nm in c("scaleFactors", "scaleFactor0", "scaleFactorEta"))
			{
				adsState[[k]]$z[[nm]] <<- z[[nm]]
			}
		}
	}

	##@adsGammaDraw internal multi_siena; gamma for a proposal in d dimensions
	adsGammaDraw <- function(d, which)
	{
		g <- if (is.null(z$adsGammaValue))
			z$adsGammaFactor[which] * 2.38/sqrt(2*d) else z$adsGammaValue
		if (z$adsRandomGamma)
		{
			g <- g * runif(1, 0.5, 1.5)
		}
		g
	}

	##@MCMCcycleADS internal multi_siena; MCMCcycle for the population
	MCMCcycleADS <- function(nrunMH, nSampVar, nSampCons, nSampRate, bgain)
	{
		K <- z$adsChains
		for (k in 1:K)
		{
			adsLoad(k)
			startCycle(nrunMH)
			adsSave(k)
		}
		for (i in 1:nrunMH)
		{
			if (i%%10 == 0)
			{
				sienaMessage(".") # show something is happening
				flush.console()
			}
			# The MH steps of the ML chains of all members in one call (in
			# threads if nbrNodes >= 2), each with the current parameters
			# of its member; before Step 27 one call per member.
			ansAll <- bayesChainStepsAll(zsmall,
				lapply(1:K, function(k) adsState[[k]]$z$thetaMat))
			nr <- nrow(z$callGrid)
			for (k in 1:K)
			{
				adsLoad(k)
				rows <- (k - 1) * nr + seq_len(nr)
				cycleIteration(i, nSampVar, nSampCons, nSampRate, TRUE, bgain,
					ans=lapply(ansAll, `[`, rows))
				adsSave(k)
			}
			adsMove()
		}
		for (k in 1:K)
		{
			adsLoad(k)
			endCycle(nrunMH)
			adsSave(k)
		}
		adsLoad(1)
	}

	##@adsMove internal multi_siena; differential evolution proposals for
	## all members, the two halves of the population in turn
	adsMove <- function()
	{
		K <- z$adsChains
		acceptsBefore <- z$adsAccepts
		half <- K %/% 2
		blocks <- list(1:half, (half + 1):K)
		for (b in 1:2)
		{
			others <- blocks[[3 - b]]
			for (k in blocks[[b]])
			{
				pair <- others[sample.int(length(others), 2)]
				adsLoad(k)
				adsStepMember(k, adsState[[pair[1]]]$z$thetaMat,
					adsState[[pair[2]]]$z$thetaMat)
				adsSave(k)
			}
		}
		z$adsProposals <<- z$adsProposals + 1
		if (adsAdapting)
		{
			acc <- z$adsAccepts - acceptsBefore
			rate <- c(mean(acc[, 1:z$nGroup]), mean(acc[, z$nGroup + 1]))
			target <- rep_len(targetMHProb, 2)
			use <- c(z$p1 > 0, any(z$set2))
			adsAdaptSteps <<- adsAdaptSteps + 1
			lf <- log(z$adsGammaFactor) +
				use * (rate - target) / (adsAdaptSteps + 1)^0.6
			# gamma between 0.001 and 10, as in Bergm (d = 1 is the widest)
			z$adsGammaFactor <<- pmin(pmax(exp(lf), 0.001/2.38*sqrt(2)),
				10/2.38*sqrt(2))
		}
		adsLoad(1)
	}

	##@adsStepMember internal multi_siena; differential evolution proposals
	## for member k (loaded) with direction thetaA - thetaB
	adsStepMember <- function(k, thetaA, thetaB)
	{
		if (z$p1 > 0)
		{
			# the prior of the varying parameters given mu and Sigma
			evs <- eigen(z$SigmaTemp, symmetric=TRUE, only.values=TRUE)$values
			sigInv <- chol2inv(chol(z$SigmaTemp))
			thetaOld <- z$thetaMat
			thetaNew <- thetaOld
			g <- adsGammaDraw(sum(!is.na(thetaOld[1, z$set1])), 1)
			logJacobian <- rep(0, z$nGroup)
			for (i in 1:z$nGroup)
			{
				# in the proposal coordinates (log for the rates; Step 27)
				tmp <- thetaOld[i, z$set1]
				use <- !is.na(tmp)
				mask <- rateMaskOf(use, sum(use))
				d <- g * (toProposalScale(thetaA[i, z$set1][use], mask) -
					toProposalScale(thetaB[i, z$set1][use], mask)) +
					rmvnormChol(z$proposalChol[[i]], adsNoise * z$scaleFactors[i])
				moved <- moveCoordinates(tmp[use], d, mask)
				tmp[use] <- moved$x
				logJacobian[i] <- moved$logJacobian
				thetaNew[i, z$set1] <- tmp
			}
			sel <- varyingSelection()
			fullOld <- bayesGroupParameters(z, thetaOld)[, sel, drop=FALSE]
			fullNew <- bayesGroupParameters(z, thetaNew)[, sel, drop=FALSE]
			priorDif <- sapply(1:z$nGroup, function(i)
				{
					dmvnorm2(fullNew[i, ], mean=z$muTemp, evs=evs,
						sigma.inv=sigInv) -
					dmvnorm2(fullOld[i, ], mean=z$muTemp, evs=evs,
						sigma.inv=sigInv)
				})
			logpOld <- currentLoglik()
			z$thetaMat <<- thetaNew
			logpNew <- bayesLoglik(z)
			proposalProbability <- priorDif + logpNew - logpOld + logJacobian
			accept <- (log(runif(z$nGroup)) < proposalProbability)
			accept[is.na(accept)] <- FALSE
			z$thetaMat[!accept, ] <<- thetaOld[!accept, ]
			keepLoglik(thetaNew, logpNew, thetaOld, logpOld)
			z$adsAccepts[k, 1:z$nGroup] <<- z$adsAccepts[k, 1:z$nGroup] + accept
		}
		if (any(z$set2))
		{
			g <- adsGammaDraw(z$p2, 2)
			thetaOld <- z$thetaMat
			thetaNew <- thetaOld
			etaChange <- g * (thetaA[1, z$set2] - thetaB[1, z$set2]) +
				rmvnormChol(z$proposalC0etaChol, adsNoise * z$scaleFactorEta)
			thetaNew[, z$set2] <- thetaOld[, z$set2] +
				matrix(etaChange, z$nGroup, z$p2, byrow=TRUE)
			logpOld <- currentLoglik()
			z$thetaMat <<- thetaNew
			logpNew <- bayesLoglik(z)
			proposalProbability <- sum(logpNew - logpOld)
			if (z$anyPriorEta)
			{
				partEtaOld <- thetaOld[1, z$set2][z$set2prior] - z$priorMuEta
				partEtaNew <- thetaNew[1, z$set2][z$set2prior] - z$priorMuEta
				proposalProbability <- proposalProbability +
					sum(z$priorInfoEta * (partEtaOld^2 - partEtaNew^2))
			}
			accept <- (log(runif(1)) < proposalProbability)
			if (is.na(accept)) {accept <- FALSE}
			if (!accept)
			{
				z$thetaMat <<- thetaOld
			}
			keepLoglik(thetaNew, logpNew, thetaOld, logpOld)
			z$adsAccepts[k, z$nGroup + 1] <<-
				z$adsAccepts[k, z$nGroup + 1] + accept
		}
	}

	##@thetaMati internal multi_siena; coordinate for group i
	thetaMati <- function(i)
	{
			par.thisgroup  <- union(z$ratePositions[[i]],
									which(z$varyingObjectiveParameters))
			par.thisgroup <- sort(union(par.thisgroup, which(z$set2)))
			z$thetaMat[i,par.thisgroup]
	}

	##@sampleVaryingParameters internal multi_siena; propose new parameters
	## and accept them or not
	## Replace accepted new parameters only if change.
	## If z$incidentalBasicRates, for the basic rate parameters
	## not a Bayesian MH step but a Robbins Monro step is made.
	## (Step 27) The random walk is made in the proposal coordinates: log of
	## the basic rates (the Jacobian enters the acceptance probability), so
	## that rates stay positive without the truncation at 0.01, which was not
	## a symmetric MH step; the normal draws use the Cholesky factors of the
	## proposal covariance matrices (proposalChol) instead of mvrnorm's eigen
	## decomposition. The acceptance probabilities are kept in
	## z$accProbVarying for the adaptation of the scale factors.
	sampleVaryingParameters <- function(change=TRUE, bgain, onlyRates=FALSE)
	{
		## require(MASS)
		if (z$incidentalBasicRates)
		{
			if ((change)&&(bgain > 0))
			{
		# Robbins-Monro step for basic rate parameters
		# Basic rate parameters truncated to minimum value of 0.1.
		# Smaller gain parameter is used because the groupwise rate parameters
		# are less stable; and these steps are done much more
		# frequently than those for the global parameters.
				scores <- bayesScores(z)
# this goes wrong for more than 1 period:
# incompatible dimensions in the following statement.
# see the definition of getProbabilitiesFromC down in this file,
# which also has some uncertainty.
# if incidentalBasicRates is going to be used for more than 1 period,
# this should be repaired.
				z$thetaMat[,z$basicRate] <<-
					pmax(z$thetaMat[,z$basicRate] +
					bgain*z$factorsBasicRate*t(scores[z$basicRate,]), 0.1)
		# Drop the structurally zero elements for storage purposes.
				z$thescores <<- sapply(1:z$nGroup,
					function(i){scores[z$ratePositions[[i]], i]})
			}
		# Basic rate parameters must be masked:
# when this will be revived, it should be thoroughly checked;
# the two calls of dmvnorm below used to be
#		dmvnorm(tmp[use],  mean=z$muTemp[restrictProposal],
#					sigma=z$SigmaTemp[restrictProposal,restrictProposal]) #density
			restrictProposal <- z$objectiveInVarying
		}
		else # !z$incidentalBasicRates
		{
			if (onlyRates)
			{
				# sample only rate parameters
				restrictProposal <- !z$objectiveInVarying
			}
			else if (z$priorRatesFromData < 0)
			{
				restrictProposal <- rep(TRUE, sum(z$objectiveInVarying))
			}
			else
			{
				restrictProposal <- rep(TRUE, z$p1) # no restriction
			}
		}
		# do the fandango
		## a multivariate normal with covariance matrix proposalCov
		## multiplied by a scale factor which varies between groups,
		## in the proposal coordinates (log for the basic rates)
		thetaOld <- z$thetaMat
		thetaNew <- thetaOld
		logJacobian <- rep(0, z$nGroup)
		for (i in 1:z$nGroup)
		{
			tmp <- thetaOld[i, z$set1]
			use <- (!is.na(tmp))
			if (onlyRates){use[!z$basicRate[z$set1]] <- FALSE}
			# !is.na to get rid of parameters for other groups
			rp <- restrictProposal
			if (isTRUE(z$anyLatent) && (length(rp) != nrow(z$proposalCov[[i]])))
			{
				# (Step 28) the group's own coordinates (fewer periods)
				rp <- rp[!is.na(bayesGroupSlots(z, i)[varyingSelection()])]
			}
			R <- if (all(rp)) z$proposalChol[[i]] else
				cholSafe(z$proposalCov[[i]][rp, rp, drop=FALSE])
			d <- rmvnormChol(R, z$scaleFactors[i])
			moved <- moveCoordinates(tmp[use], d,
				rateMaskOf(use, length(d)))
			tmp[use] <- moved$x
			logJacobian[i] <- moved$logJacobian
			thetaNew[i, z$set1] <- tmp
		}
		if (onlyRates)
		{
			restrictProposal <- rep(TRUE, z$p1) # no restriction from here on
		}
		# the prior of the group's vector given mu and Sigma (Step 28: with the
		# latent rates of periods the group does not have; with all periods
		# these are the set1 parameters of the group, in the same order)
		sel <- varyingSelection()
		fullOld <- bayesGroupParameters(z, thetaOld)[, sel, drop=FALSE]
		fullNew <- bayesGroupParameters(z, thetaNew)[, sel, drop=FALSE]
		priorOld <- sapply(1:z$nGroup, function(i)
				{
					dmvnorm2(fullOld[i, ],	mean=z$muTemp, evs=z$SigmaTemp.evs,
										sigma.inv=z$SigmaTemp.inv) #density
				}
				)
		priorNew <- sapply(1:z$nGroup, function(i)
				{
					dmvnorm2(fullNew[i, ],	mean=z$muTemp, evs=z$SigmaTemp.evs,
										sigma.inv=z$SigmaTemp.inv) #density
				}
				)
		# use z still with z$thetaMat = thetaOld:
		thetaForOld <- z$thetaMat
		logpOld <- currentLoglik()
		z$thetaMat <<- thetaNew
		logpNew <- bayesLoglik(z)

		if (any(is.na(logpNew))) # This was a bug, hopefully does not occur any more
		{
			save(z,file="ErrorPartialBayesResult.RData")
			message("Current object saved as ErrorPartialBayesResult.RData ")
			sienaPrint(z$thetaMat)
			message("(is.na(logpNew)) for ", which(is.na(logpNew)))
			message("thetaMat for NA coordinates")
			for (i in which(is.na(logpNew))){byM(thetaMati(i))}
		}
		proposalProbability <- priorNew - priorOld + logpNew - logpOld +
			logJacobian
		acceptProposals <- (log(runif(length(proposalProbability))) <
							proposalProbability)
		acceptProposals[is.na(acceptProposals)] <- FALSE # very rare but it did happen
		accProb <- exp(pmax(pmin(proposalProbability,0), -100))
		accProb[is.na(accProb)] <- 1.0e-20
		if (!onlyRates)
		{
			# (for adaptScaleFactors: the full step, not the extra rate steps)
			z$accProbVarying <<- accProb
		}
		if (change)
		{
			z$thetaMat[!acceptProposals, ] <<- thetaOld[!acceptProposals, ]
			proposals.accept <- acceptProposals
		}
		else
		{# used for improveMH, so that it is better to use probabilities
				# for proposals.accept than actual acceptances
			z$thetaMat <<- thetaOld
			proposals.accept <- accProb
			# truncation at -100 to avoid rare cases of production of NAs
		}
		keepLoglik(thetaNew, logpNew, thetaForOld, logpOld)
		if (any(is.na(proposals.accept)))
		{
			warning("The acceptance probabilities of the proposals are NA ",
				"for groups ", paste(which(is.na(proposals.accept)),
					collapse = ", "),
				if (initgainGroupwise > 0.0)
					paste0("; perhaps the estimation diverges: if so, use a ",
						"smaller value of initgainGroupwise"),
				".", call. = FALSE)
		}
		proposals.accept
	} # end sampleVaryingParameters


	##@sampleConstantParameters internal multi_siena; propose new parameters
	## eta (the non-varying i.e. constant parameters), and accept them or not
	## Replace accepted new parameters only if change.
	## (varying and nonvarying)
	sampleConstantParameters <- function(change=TRUE)
	{
	# do the chamarrita
	# get a multivariate normal with covariance matrix
	# proposalC0eta multiplied by a scale factor (Cholesky factor: Step 27)
		etaChange <- rmvnormChol(z$proposalC0etaChol, z$scaleFactorEta)
		thetaOld <- z$thetaMat
		thetaNew <- thetaOld
		thetaNew[, z$set2] <- thetaOld[, z$set2] +
						matrix(etaChange, z$nGroup, z$p2, byrow=TRUE)
		# use z still with z$thetaMat = thetaOld:
		logpOld <- currentLoglik()
		z$thetaMat <<- thetaNew
		logpNew <- bayesLoglik(z)
		if (z$anyPriorEta)
		{
			partEtaOld <- thetaOld[1, z$set2][z$set2prior] - z$priorMuEta
			partEtaNew <- thetaNew[1, z$set2][z$set2prior] - z$priorMuEta
			logPriorDif <- sum(z$priorInfoEta * (partEtaOld^2 - partEtaNew^2))
			proposalProbability <- sum(logpNew - logpOld) + logPriorDif
		}
		else
		{
			proposalProbability <- sum(logpNew - logpOld)
		}
# cat("eta proposal	 ", proposalProbability,  ", ", logpNew, ", ", logpOld, "\n")
		constantPar.accept <- (log(runif(1)) < proposalProbability)
		if (is.na(constantPar.accept)){constantPar.accept <- FALSE}
		z$accProbEta <<- if (is.na(proposalProbability)) 0 else
			exp(min(proposalProbability, 0))
		if (change)
		{
			z$acceptEta <<- constantPar.accept
			if (!constantPar.accept)
			{
			z$thetaMat <<- thetaOld
			}
		}
		else
		{# used for improveMH, so that it is better to use probabilities
				# for z$accept than actual acceptances
			z$acceptEta <<- exp(min(proposalProbability, 0))
			z$thetaMat <<- thetaOld
		}
		keepLoglik(thetaNew, logpNew, thetaOld, logpOld)
	} # end sampleConstantParameters

	##@rateMaskOf internal multi_siena; which of the proposed coordinates
	## (thetaMat[i, z$set1][use]) are basic rates; none if the dimensions do
	## not agree (then the proposal is additive, as before)
	rateMaskOf <- function(use, nd)
	{
		mask <- z$basicRate[z$set1][use]
		if (length(mask) != nd || z$incidentalBasicRates)
		{
			mask <- rep(FALSE, nd)
		}
		mask
	}

	##@moveCoordinates internal multi_siena; x + d in the proposal
	## coordinates: log for the basic rates (rateMask). Returns the new x and
	## the log Jacobian log(new rates / old rates) = sum(d[rateMask]).
	moveCoordinates <- function(x, d, rateMask)
	{
		x[!rateMask] <- x[!rateMask] + d[!rateMask]
		x[rateMask] <- x[rateMask] * exp(d[rateMask])
		list(x=x, logJacobian=sum(d[rateMask]))
	}

	##@toProposalScale internal multi_siena; x in the proposal coordinates
	toProposalScale <- function(x, rateMask)
	{
		x[rateMask] <- log(x[rateMask])
		x
	}

	##@oneGroupParameters internal multi_siena; the varying parameters of
	## the single group, in the order of muTemp (as for muTemp in
	## initializeBayes)
	oneGroupParameters <- function()
	{
		sel <- if (z$priorRatesFromData < 0) z$varyingGeneralParametersInGroup
			else z$randomParametersInGroup
		bayesGroupParameters(z)[1, sel]
	}

	##@reportMuSigma internal multi_siena; progress report of iteration ii:
	## mu, eta and Sigma; for one group the parameters of the group (mu and
	## Sigma are then the fixed prior)
	reportMuSigma <- function(ii, digits)
	{
		if (isTRUE(z$oneGroup))
		{
			sienaMessage("\nParameters = ", round(z$ThinPosteriorMu[ii,],3), "\n")
			return(invisible())
		}
		sienaMessage("\nMu = ", round(z$muTemp,3), "\nEta = ",
			round(z$ThinPosteriorEta[ii,],3), "\nSigma = \n")
		sienaPrint(round(z$SigmaTemp,digits))
	}
	##@setPriorSigmaFromPrewarm internal multi_siena; priorSigma from the
	## pre-warming phase: the average over its cycles of the covariance
	## matrix between the groups of the varying parameters, times
	## reductionFactor (as for the rates; the draws of the groups also vary
	## by their posterior uncertainty), plus 0.01 on the diagonal. With
	## priorRatesFromData 1 or 2 the rates keep their prior from the data.
	setPriorSigmaFromPrewarm <- function(sumCov, n)
	{
		if ((n <= 0) || is.null(sumCov))
		{
			warning('priorSigmaFromPrewarm needs at least two groups, ',
				'randomly varying parameters and a pre-warming phase ',
				'(nprewarm >= 1); priorSigma is not changed.',
				noBreaks. = TRUE)
			return(invisible(NULL))
		}
		S <- reductionFactor * sumCov / n
		diag(S) <- diag(S) + 0.01
		replace <- rep(TRUE, z$p1)
		if ((z$priorRatesFromData > 0) && !z$incidentalBasicRates)
		{
			replace <- z$objectiveInVarying
		}
		if (!any(replace))
		{
			return(invisible(NULL))
		}
		newSigma <- z$priorSigma
		newSigma[replace, ] <- 0
		newSigma[, replace] <- 0
		newSigma[replace, replace] <- S[replace, replace]
		if (inherits(try(chol(newSigma), silent=TRUE), "try-error"))
		{
			warning('The covariance matrix of the pre-warming phase is not ',
				'positive definite; priorSigma is not changed.',
				noBreaks. = TRUE)
			return(invisible(NULL))
		}
		z$priorSigma <<- newSigma
		z$priorSigmaFromPrewarm <<- TRUE
		sienaMessage('priorSigma from the pre-warming phase (',
			n, ' cycles); standard deviations:\n')
		sds <- sqrt(diag(newSigma))
		if (length(z$effectName) == length(varyingSelection()))
		{
			names(sds) <- z$effectName[varyingSelection()]
		}
		sienaPrint(round(sds, 3))
	}

	##@shiftPossible internal multi_siena; whether the joint shift of mu and
	## the varying parameters of all groups is made
	shiftPossible <- function()
	{
		(z$p1 > 0) && (z$nGroup > 1) && !z$incidentalBasicRates &&
			(z$priorRatesFromData >= 0) && !is.null(z$scaleFactorShift)
	}

	##@sampleShift internal multi_siena; (Step 27) MH step that shifts mu and
	## the varying parameters theta_j of all groups by the same vector d:
	## theta_j - mu does not change, so the prior of theta_j given mu, Sigma
	## does not either; the acceptance probability has the likelihoods of all
	## groups and (if priorKappa > 0) the prior of mu. This moves the
	## parameters along the direction in which theta_j and mu are strongly
	## dependent (small groups), which the other steps do only slowly.
	## d ~ N(0, scaleFactorShift * SigmaTemp / nGroup), the scale of the
	## posterior of mu given the theta_j.
	sampleShift <- function(change=TRUE)
	{
		R <- cholSafe(z$SigmaTemp / z$nGroup)
		d <- rmvnormChol(R, z$scaleFactorShift)
		thetaOld <- z$thetaMat
		thetaNew <- thetaOld
		latentNew <- z$latent
		sel <- which(varyingSelection())
		if (length(sel) != z$p1)
		{
			return(invisible(NULL))
		}
		for (i in 1:z$nGroup)
		{
			# the group's elements in mu (Step 28: the latent rates of periods
			# the group does not have shift as well)
			cols <- bayesGroupSlots(z, i)[sel]
			ok <- !is.na(cols)
			thetaNew[i, cols[ok]] <- thetaOld[i, cols[ok]] + d[ok]
			if (any(!ok))
			{
				latentNew[i, sel[!ok]] <- latentNew[i, sel[!ok]] + d[!ok]
			}
		}
		muOld <- as.vector(z$muTemp)
		muNew <- muOld + d
		rates <- matrix(z$basicRate, z$nGroup, ncol(thetaNew), byrow=TRUE)
		outside <- any(thetaNew[rates & !is.na(thetaNew)] <= 0)
		logPrior <- 0
		if (z$priorKappa > 0)
		{
			a <- muNew - z$priorMu
			b <- muOld - z$priorMu
			logPrior <- -0.5 * z$priorKappa *
				(sum(a * (z$SigmaTemp.inv %*% a)) - sum(b * (z$SigmaTemp.inv %*% b)))
		}
		if (outside)
		{
			proposalProbability <- -Inf
			logpNew <- NULL
		}
		else
		{
			logpOld <- currentLoglik()
			z$thetaMat <<- thetaNew
			logpNew <- bayesLoglik(z)
			proposalProbability <- sum(logpNew - logpOld) + logPrior
		}
		accept <- (log(runif(1)) < proposalProbability)
		if (is.na(accept)) {accept <- FALSE}
		z$accProbShift <<- if (is.na(proposalProbability)) 0 else
			exp(min(proposalProbability, 0))
		if (change)
		{
			z$shiftProposals <<- z$shiftProposals + 1
			z$shiftAccepts <<- z$shiftAccepts + accept
		}
		if (change && accept)
		{
			z$muTemp <<- matrix(muNew, ncol=1)
			z$latent <<- latentNew
		}
		else
		{
			z$thetaMat <<- thetaOld
		}
		if (!is.null(logpNew))
		{
			keepLoglik(thetaNew, logpNew, thetaOld, logpOld)
		}
	}

	##@adaptScaleFactors internal multi_siena; (Step 27) Robbins-Monro
	## adaptation of the scale factors of the random walk proposals during
	## the prewarming and warming phases (instead of improveMH):
	## log factor += (acceptance probability - target) / (n + 1)^0.6,
	## for every group, for eta and for the shift; fixed in the main phase.
	adaptScaleFactors <- function()
	{
		if (!adaptScales)
		{
			return(invisible(NULL))
		}
		n <- z$adaptSteps <<- z$adaptSteps + 1
		gain <- 1 / (n + 1)^0.6
		target <- rep_len(targetMHProb, 2)
		bound <- function(x) pmin(pmax(x, 1e-6), 1e3)
		if ((z$p1 > 0) && !is.null(z$accProbVarying))
		{
			z$scaleFactors <<- bound(z$scaleFactors *
				exp(gain * (z$accProbVarying - target[1])))
		}
		if (any(z$set2) && !is.null(z$accProbEta))
		{
			z$scaleFactorEta <<- bound(z$scaleFactorEta *
				exp(gain * (z$accProbEta - target[2])))
		}
		if (shiftPossible() && !is.null(z$accProbShift))
		{
			z$scaleFactorShift <<- bound(z$scaleFactorShift *
				exp(gain * (z$accProbShift - target[1])))
		}
	}

	##@collectDraws internal multi_siena; (Step 27) sums of the draws (in the
	## proposal coordinates) of the varying parameters of each group and of
	## eta, for new proposal covariance matrices (updateProposalCov); by
	## member of the population of adaptive direction sampling, so that the
	## covariance matrices are within the chains (the members start apart)
	collectDraws <- function()
	{
		if (!collecting)
		{
			return(invisible(NULL))
		}
		key <- if (is.null(adsState)) 1L else z$adsMember + 1L
		if (length(drawSums) < key || is.null(drawSums[[key]]))
		{
			drawSums[[key]] <<- list(groups=list(), eta=NULL)
		}
		add <- function(acc, x)
		{
			if (is.null(acc))
			{
				acc <- list(n=0, s=0 * x, ss=0 * tcrossprod(x))
			}
			acc$n <- acc$n + 1
			acc$s <- acc$s + x
			acc$ss <- acc$ss + tcrossprod(x)
			acc
		}
		if (z$p1 > 0)
		{
			for (i in 1:z$nGroup)
			{
				tmp <- z$thetaMat[i, z$set1]
				use <- !is.na(tmp)
				if (sum(use) == nrow(z$proposalCov[[i]]))
				{
					drawSums[[key]]$groups[[i]] <<- add(
						drawSums[[key]]$groups[i][[1]],
						toProposalScale(tmp[use], rateMaskOf(use, sum(use))))
				}
			}
		}
		if (any(z$set2))
		{
			drawSums[[key]]$eta <<- add(drawSums[[key]]$eta,
				z$thetaMat[1, z$set2])
		}
	}

	##@updateProposalCov internal multi_siena; (Step 27) new proposal
	## covariance matrices from the collected draws (Haario et al. 2001):
	## the sample covariance matrix (pooled within the members of the
	## population, if any), shrunk towards the previous one with weight
	## n0 = 2(d + 1) for the previous, and scale factors 2.38^2/d (to be
	## adapted further during the rest of the warming phase).
	updateProposalCov <- function()
	{
		# accs: the sums of the members (NULL for members without draws)
		newCov <- function(accs, old)
		{
			accs <- Filter(function(a) !is.null(a) && a$n >= 2, accs)
			n <- sum(vapply(accs, function(a) a$n, numeric(1)))
			if (length(accs) == 0 || n - length(accs) < 2)
			{
				return(NULL)
			}
			W <- Reduce(`+`, lapply(accs, function(a)
				a$ss - tcrossprod(a$s) / a$n))
			S <- W / (n - length(accs))
			n0 <- 2 * (nrow(old) + 1)
			w <- n / (n + n0)
			w * S + (1 - w) * old
		}
		changed <- FALSE
		if (z$p1 > 0)
		{
			for (i in 1:z$nGroup)
			{
				S <- newCov(lapply(drawSums, function(ds) ds$groups[i][[1]]),
					z$proposalCov[[i]])
				if (!is.null(S))
				{
					z$proposalCov[[i]] <<- S
					z$scaleFactors[i] <<- 2.38^2 / nrow(S)
					changed <- TRUE
				}
			}
		}
		if (any(z$set2))
		{
			S <- newCov(lapply(drawSums, `[[`, "eta"),
				as.matrix(z$proposalC0eta))
			if (!is.null(S))
			{
				z$proposalC0eta <<- S
				z$scaleFactorEta <<- 2.38^2 / nrow(S)
				changed <- TRUE
			}
		}
		drawSums <<- list()
		if (changed)
		{
			# the adaptation starts again for the new proposals
			z$adaptSteps <<- 0
			setProposalChol()
			# the population members get the same proposals
			if (!is.null(adsState))
			{
				for (k in seq_along(adsState))
				{
					adsState[[k]]$z$scaleFactors <<- z$scaleFactors
					adsState[[k]]$z$scaleFactorEta <<- z$scaleFactorEta
					adsState[[k]]$z$adaptSteps <<- 0
				}
			}
		}
	}

	##@initProposals internal multi_siena; (Step 27) proposals in the
	## coordinates with log rates, their Cholesky factors, the scale factor
	## of the shift, the counters of the adaptation
	initProposals <- function()
	{
		if (is.null(z$scaleFactorShift))
		{
			z$scaleFactorShift <<- if (z$p1 > 0) 2.38^2 / z$p1 else 1
		}
		z$adaptSteps <<- 0
		z$shiftAccepts <<- 0
		z$shiftProposals <<- 0
		proposalToLogRates()
		setProposalChol()
	}

	##@setProposalChol internal multi_siena; Cholesky factors of the proposal
	## covariance matrices
	setProposalChol <- function()
	{
		z$proposalChol <<- lapply(z$proposalCov, cholSafe)
		z$proposalC0etaChol <<- if (any(z$set2))
			cholSafe(as.matrix(z$proposalC0eta)) else NULL
	}

	##@proposalToLogRates internal multi_siena; (Step 27) the proposal
	## covariance matrices were for the rates themselves; now for their logs:
	## the delta method, var(log r) = var(r) / r^2, with the current rates
	proposalToLogRates <- function()
	{
		if (isTRUE(z$proposalLogRates) || z$incidentalBasicRates)
		{
			return(invisible(NULL))
		}
		for (i in 1:z$nGroup)
		{
			tmp <- z$thetaMat[i, z$set1]
			use <- !is.na(tmp)
			S <- z$proposalCov[[i]]
			if (sum(use) == nrow(S))
			{
				mask <- rateMaskOf(use, sum(use))
				f <- ifelse(mask, 1 / tmp[use], 1)
				z$proposalCov[[i]] <<- S * tcrossprod(f)
			}
		}
		z$proposalLogRates <<- TRUE
	}

	##@currentLoglik internal multi_siena; log likelihood per group of the
	## stored chains for z$thetaMat. Taken from logpCache if that was
	## computed for exactly these parameters since the chains last changed
	## (the log likelihood of a group depends only on its row of thetaMat
	## and its chains, and is computed without random numbers), else computed.
	currentLoglik <- function()
	{
		if (!is.null(logpCache) &&
			identical(logpCache$theta, z$thetaMat, num.eq=FALSE))
		{
			logpCache$logp
		}
		else
		{
			bayesLoglik(z)
		}
	}

	##@keepLoglik internal multi_siena; after a proposal: logpCache gets the
	## log likelihoods for the new z$thetaMat, each group's from the proposed
	## (thetaA, logpA) or the old (thetaB, logpB) parameters, whichever its
	## row is exactly equal to; none if some row equals neither.
	keepLoglik <- function(thetaA, logpA, thetaB, logpB)
	{
		logp <- rep(NA_real_, z$nGroup)
		for (g in seq_len(z$nGroup))
		{
			if (identical(z$thetaMat[g, ], thetaA[g, ], num.eq=FALSE))
			{
				logp[g] <- logpA[g]
			}
			else if (identical(z$thetaMat[g, ], thetaB[g, ], num.eq=FALSE))
			{
				logp[g] <- logpB[g]
			}
		}
		logpCache <<- if (anyNA(logp)) NULL else
			list(theta=z$thetaMat, logp=logp)
	}

	##@sampleMuSigma internal multi_siena;
	## Gibbs algorithm to sample new Mu and Sigma parameters
	sampleMuSigma <- function()
		{
		invWish <- function(v,S,delta0){
		# Draw from the inverse Wishart distribution with df v
		# and scale matrix S
		# inefficient if drawn multiply for the same S
		protectedInverse(rWishart(1,v,protectedInverse(S, delta0))[,,1], delta0)
		}
		# Potential bug 18 fixed (Step 28): the parameter vectors of the groups
		# (with the latent rates of periods a group does not have), instead of
		# matrix(z$thetaMat[!is.na(z$thetaMat)], z$nGroup, ...), which for
		# groups with two or more periods put rates of different groups and
		# periods in one row. Identical for one period per group.
		Thetas <- t(bayesGroupParameters(z))[varyingSelection(), , drop=FALSE]
		muhat <- rowMeans( Thetas )# the average across groups
		matQ <- (z$nGroup - 1)*cov(t(Thetas))
# prior Lambda = z$priorDf*z$priorSigma
		if (z$priorKappa <= 0) # then z$priorKappa == 0
		{
			z$SigmaTemp <<- invWish(z$priorDf + z$nGroup,
									z$priorDf*z$priorSigma + matQ, z$delta)
			z$muTemp <<- t(chol( ( z$nGroup )^(-1)*z$SigmaTemp )) %*%
										rnorm( z$p1 , 0 , 1 ) + muhat
		}
		else
		{
			z$SigmaTemp <<- invWish(z$priorDf + z$nGroup,
				z$priorDf*z$priorSigma + matQ +
				(z$priorKappa*z$nGroup/(z$priorKappa + z$nGroup))*
				tcrossprod( muhat - z$priorMu, muhat - z$priorMu ), z$delta)
			z$muTemp <<- t(chol( ( z$priorKappa + z$nGroup )^(-1)*z$SigmaTemp )) %*%
				rnorm( z$p1 , 0 , 1 ) +
				(z$nGroup/( z$priorKappa + z$nGroup ))*muhat +
				(z$priorKappa/( z$priorKappa + z$nGroup ))*z$priorMu
		}
	}

	correctMatrix <- function(S, delt){
	# Give S eigenvalues at least delt.
		# Adapted from function make.positive.definite in package corpcor
		# which uses a method by Higham (Linear Algebra Appl 1988)
		# but changed to make the matrix positive definite (psd)
		# instead of nonnegative definite.
		# The idea is to left-truncate all eigenvalues to delta0.
		# The construction with tol, not used now,
		# is to ensure positive definiteness given numerical inaccuracy.
		# This is applied to the correlation matrix;
		# as sqrt(diagonal elements) of SigmaTemp used for the standardization,
		# the old (before update) values standdev are used,
		# because those are known to be positive.
#			corrMatrix <- diag(1/standdev, nrow=lsd) %*%
#				S %*% diag(1/standdev, nrow=lsd)
		es <- eigen(S)
#			es <- eigen(corrMatrix)
			esv <- es$values
			# Read the following maths as if delta = .Machine$double.eps = 0.
#			if (min(esv) <= .Machine$double.eps)
		if (min(esv) < delt)
			{
				message("correctMatrix: Eigenvalues Sigma = ",  noquote(paste(sort(esv)," ")))
#				tol <- dd*max(abs(esv))*.Machine$double.eps
#				delt <-	 2*tol # factor two is just to make sure the resulting
				# matrix passes all numerical tests of positive definiteness
				# TS: I replace this delta by a larger number
				tau <- pmax(0, delt - esv)
				message("Smallest eigenvalue of Sigma now is ",
								min(esv),"; make posdef.")
				dm =  es$vectors %*%
						diag(tau, nrow=length(tau)) %*% t(es$vectors)
#		diag(standdev, nrow=length(tau)) %*% (corrMatrix + dm) %*% diag(standdev, nrow=length(tau))
				S <- S + dm
				z$correctSigma <<- z$correctSigma + 1
			}
		S
		}

	##@varyingSelection internal multi_siena; the elements of the parameter
	## vector of a group (bayesGroupParameters) that are in mu and Sigma
	varyingSelection <- function()
	{
		if (z$priorRatesFromData < 0) z$varyingGeneralParametersInGroup else
			z$randomParametersInGroup
	}

	##@sampleLatent internal multi_siena; (Step 28) Gibbs step for the rates
	## of the periods a group does not have: from their conditional normal
	## distribution given the group's other varying parameters, mu and Sigma.
	## They have no likelihood, so they do not change the posterior of the
	## other parameters; they make the groups' vectors complete for mu and
	## Sigma, and for the prior of the groupwise parameters.
	sampleLatent <- function()
	{
		if (!isTRUE(z$anyLatent) || is.null(z$latent) || (z$p1 <= 0))
		{
			return(invisible(NULL))
		}
		sel <- which(varyingSelection())
		mu <- as.vector(z$muTemp)
		S <- z$SigmaTemp
		full <- bayesGroupParameters(z)
		for (i in 1:z$nGroup)
		{
			miss <- is.na(z$groupSlots[[i]][sel])
			if (!any(miss))
			{
				next
			}
			x <- full[i, sel]
			if (all(miss))
			{
				m <- mu
				C <- S
			}
			else
			{
				A <- S[miss, !miss, drop=FALSE] %*%
					chol2inv(cholSafe(S[!miss, !miss, drop=FALSE]))
				m <- mu[miss] + drop(A %*% (x[!miss] - mu[!miss]))
				C <- S[miss, miss, drop=FALSE] -
					A %*% S[!miss, miss, drop=FALSE]
				C <- (C + t(C)) / 2
			}
			z$latent[i, sel[miss]] <<- m + rmvnormChol(cholSafe(C))
		}
	}

	##@averageTheta internal multi_siena; algorithm to average past theta values
	averageTheta <- function(z)
	{
		thetaMean <- rep(NA, z$pp)
		for (group in 1:z$nGroup)
		{
			m <- bayesRateMap(z, group)
			thetaMean[m$cols] <-	colMeans(
				z$ThinParameters[, group, m$slots,
						drop=FALSE], na.rm=TRUE)
		}
		if ((z$priorRatesFromData <0) | z$incidentalBasicRates)
		{
		# then (z$set1)&(!z$basicRate) == (z$set1); just for clarity we write:
		thetaMean[(z$set1)&(!z$basicRate)] <- colMeans(
					z$ThinPosteriorMu[,, drop=FALSE], na.rm=TRUE)
		}
		else
		{
			thetaMean[(z$set1)&(!z$basicRate)] <- colMeans(
					z$ThinPosteriorMu[,z$objectiveInVarying,
							drop=FALSE], na.rm=TRUE)
		}
		thetaMean[z$set2] <- colMeans(z$ThinPosteriorEta[,, drop=FALSE], na.rm=TRUE)
		thetaMean[z$fix & (!z$basicRate)] <- z$thetaMat[1,z$fix & (!z$basicRate)]
		thetaMean
	}

	##@somePlots make some plots during operation of the function
	# dropped in version 1.1-278.
	# probably requires storeAll
	##@savePartial makes a partial intermediate save as a sienaBayesFit object
	savePartial <- function()
	{# save intermediate results
		saveTheta <- z$theta
		saveSigma <- z$Sigma
		z$theta <<- c(z$muTemp, z$thetaMat[1, z$set2])
		# but this does not duplicate the rate parameters,
		# whereas averageTheta does duplicate. to be changed.
		z$Sigma <<- z$SigmaTemp
		save(z,file="PartialBayesResult.RData")
		z$theta <<- saveTheta
		z$Sigma <<- saveSigma
	}

##@covtrob internal multi_siena protected robust covariance matrix, with a small ridge
covtrob <- function(x){
	if (inherits(try(cr <- cov.trob(x)$cov, silent=TRUE), "try-error")){
		cr <- cov(x) + 0.05*diag(diag(cov(x)), nrow = dim(x)[2])
		}
	cr + 0.05*diag(diag(cr), nrow = dim(x)[2])
}

	## ###################################### ##
	## start of function multi_siena() proper ##
	## ###################################### ##
	if (getDocumentation != FALSE)
	{
	if (getDocumentation == TRUE)
		{
			tt <- getInternals()
			return(tt)
		}
		else ## need to run getInternals on the argument value
		{
			targs <- formals(getDocumentation[1])
			targs[seq_along(targs)] <- 1
			targs['getDocumentation'] <- TRUE
			if (length(getDocumentation) > 1)
			{
				targs['getDocumentation'] <- getDocumentation[-1]
			}
			return(do.call(getDocumentation[1], targs))
		}
	}
	# One data object: Bayesian estimation for a single group. It is made a
	# group of one; all estimated parameters then have the prior
	# N(priorMu, priorSigma) (see initializeBayes; mu and Sigma are not
	# sampled). Before, multi_siena stopped for one group.
	if (!inherits(data, "sienaGroup"))
	{
		if (inherits(data, c("sienadata", "siena")))
		{
			data <- sienaGroupCreate(list(data), singleOK=TRUE)
			# the effects object of the single data object: the same as that
			# of the group of one, except for the group name and the class
			if (inherits(effects, "sienaEffects") &&
				!inherits(effects, "sienaGroupEffects"))
			{
				effects$groupName <- names(data)[1]
				class(effects) <- c("sienaGroupEffects", class(effects))
			}
		}
		else
		{
			stop("data must be a siena data object (make_data_rsiena)",
				" or a group of them (make_group_rsiena).")
		}
	}
	# log likelihoods per group for the current chains (see currentLoglik)
	logpCache <- NULL
	# states of the members of adaptive direction sampling (adsSave)
	adsState <- NULL
	# (Step 27) adaptation of the scale factors (prewarming and warming),
	# and the collection of draws for the proposal covariance matrices
	adaptScales <- FALSE
	collecting <- FALSE
	drawSums <- list() # by member: list(groups, eta), see collectDraws
	adsAdapting <- FALSE
	adsAdaptSteps <- 0
	adsAcceptsStored <- NULL
	adsProposalsStored <- 0
	sienaMessage('\n')
	if (is.null(control_model))
	{
		control_model <- set_model_saom()
	}
	if (is.null(control_algo))
	{
		control_algo <- set_algorithm_saom()
	}
	if (is.null(control_mcmc))
	{
		control_mcmc <- set_algorithm_mcmc()
	}
	algo     <- c(control_model, control_algo)
# control_out not needed
	nmain    <- control_mcmc$nmain 
	nprewarm <- control_mcmc$nprewarm 
	nwarm    <- control_mcmc$nwarm
	checkWarmMain(nwarm, nmain)
	nrunMHBatches        <- control_mcmc$nrunMHBatches
	incidentalBasicRates <- control_mcmc$incidentalBasicRates		
	initgainGroupwise    <- control_mcmc$initgainGroupwise
	nImproveMH   <- control_mcmc$nImproveMH
	nSampRates   <- control_mcmc$nSampRates
	nSampConst   <- control_mcmc$nSampConst
	nSampVarying <- control_mcmc$nSampVarying
	initfgain    <- control_mcmc$initfgain
	targetMHProb <- control_mcmc$targetMHProb
	delta  <- control_mcmc$delta 				
	gamma  <- control_mcmc$gamma
	adsChains <- if (is.null(control_mcmc$adsChains)) 1L else
		control_mcmc$adsChains
	if (adsChains > 1)
	{
		# (with prevBayes these are those of prevBayes)
		if (!is.null(prevBayes))
		{
			incidentalADS <- isTRUE(prevBayes$incidentalBasicRates)
			ratesADS <- prevBayes$priorRatesFromData
		}
		else
		{
			incidentalADS <- incidentalBasicRates
			ratesADS <- priorRatesFromData
		}
		if (incidentalADS || (ratesADS < 0) || storeScores)
		{
			stop("Adaptive direction sampling (adsChains > 1) is not ",
				"available with incidentalBasicRates, ",
				"priorRatesFromData < 0, or storeScores.")
		}
	}

	ctime1 <- proc.time()
	ctime <- proc.time()
	if (any(effects$test))
	{
		message("Specification that some effects are tested is canceled.")
		effects$test[effects$test] <- FALSE
	}

	# how the starting values are found: siena() for all groups together
	# ("global"), for each group separately ("groups"), or not at all
	# ("none": the initial values in effects)
	initialEstimation <- control_mcmc[["initialEstimation", exact=TRUE]]
	if (is.null(initialEstimation))
	{
		initialEstimation <- "global"
	}
	initialEstimation <- match.arg(initialEstimation,
		c("global", "groups", "none"))
	if ((!is.null(prevAns)) && is.list(prevAns) &&
		!inherits(prevAns, c('sienaFit', 'sienaBayesFit')))
	{
		# a list of results of siena(), one for each group
		nGroupData <- if (inherits(data, "sienaGroup")) length(data) else 1
		if ((length(prevAns) != nGroupData) ||
			!all(vapply(prevAns, inherits, TRUE, what='sienaFit')))
		{
			stop('prevAns should be a sienaFit object, or a list of ',
				nGroupData, ' sienaFit objects, one for each group ',
				'(in the order of the groups in data).')
		}
		if (initialEstimation == "none")
		{
			stop('A list of sienaFit objects for prevAns cannot be ',
				'combined with initialEstimation = "none".')
		}
		initialEstimation <- "groups"
	}
	else if ((!is.null(prevAns)) & (!inherits(prevAns,'sienaFit')))
	{
		if (inherits(prevAns, 'sienaBayesFit'))
		{
			warning('Did you mean to use prevBayes instead of prevAns?', noBreaks. = TRUE)
		}
		stop('What you used for prevAns is not a sienaFit object')
	}
	if ((initialEstimation != "global") && inherits(prevAns, 'sienaFit'))
	{
		stop('With initialEstimation = "', initialEstimation, '", prevAns ',
			'should be NULL or a list of sienaFit objects, one for each group.')
	}
	if (priorSigmaFromPrewarm && !is.null(priorSigma))
	{
		warning('priorSigma is given; priorSigmaFromPrewarm is not used.',
			noBreaks. = TRUE)
		priorSigmaFromPrewarm <- FALSE
	}

	if (is.null(prevBayes))
	{
		z <- initializeBayes(data, effects, algo, 
						control_mcmc=control_mcmc,
						priorMeanEta=priorMeanEta, priorSigEta=priorSigEta,
						priorMu=priorMu, priorSigma=priorSigma,
						priorDf=priorDf, priorKappa=priorKappa,						
						priorRatesFromData=priorRatesFromData,
						reductionFactor=reductionFactor,
						prevAns=prevAns, usePrevOnly=usePrevOnly,
						nbrNodes=nbrNodes,
						silentstart=silentstart, clusterType=clusterType,
						initialEstimation=initialEstimation)
#		cat("Initial global model estimates\n")
#		print(z$initialResults)
#		flush.console()
		# Throw out the largest parts of z$f to save memory;
		# some part of z$f is needed for print.summary.
		# An alternative would be to retain just that part.
		z$f$minimalChain <- NULL
		z$f$chain <- NULL
		f <- FRANstore()
#		f[1:z$nGroup] <- NULL
		f$minimalChain <- NULL
		f$chain <- NULL
		FRANstore(f)
		createStores()
		z$adsChains <- adsChains
		# (exact: control_mcmc$adsGamma would match adsGammaRandom if NULL)
		z$adsGammaValue <- control_mcmc[["adsGamma", exact=TRUE]]
		z$adsRandomGamma <- isTRUE(control_mcmc[["adsGammaRandom", exact=TRUE]])
		initProposals()
		# the scale factors are adapted during prewarming and warming
		adaptScales <- TRUE
		if (storeAll)
		{
			dimnames(z$MHacceptances) <- list(NULL,
				c("InsDiag", "CancDiag", "Permute", "InsPerm",
				"DelPerm", "InsMiss",
				"DelMiss", "InsMisdat", "DelMisdat", "Move"), NULL)
			dimnames(z$MHrejections) <- list(NULL,
				c("InsDiag", "CancDiag", "Permute", "InsPerm",
				"DelPerm", "InsMiss",
				"DelMiss", "InsMisdat", "DelMisdat", "Move"), NULL)
		}
		z$sub <- 0
		zm <- list()
		zsmall <- list()

		z$nImproveMH <- nImproveMH
		z$nImproveIters <- NULL # realized number of runs in improveMH
		if  (nrunMHBatches%%2 == 1) # meaning that it is odd
		{
			sienaMessage("nrunMHBatches should be even. 1 is added to it.\n")
			nrunMHBatches <- nrunMHBatches + 1
		}
		if (nrunMHBatches >= 2)
		{
			z$nrunMHBatches <- nrunMHBatches
		}
		else
		{
			sienaMessage("nrunMHBatches increased to 2.\n")
			z$nrunMHBatches <- 2
			nrunMHBatches <- 2
		}
		z$nSampVarying <- max(nSampVarying, 1)
		if (nSampVarying < 1)
		{
			nSampVarying <- 1
			sienaMessage("nSampVarying increased to 1.\n")
		}
		z$nSampRates <- nSampRates

		if ((nSampRates > 0) && ((incidentalBasicRates) | (priorRatesFromData < 0)))
		{
			stop("If incidentalBasicRates or priorRatesFromData < 0, nSampRates should be 0.")
		}
		z$nSampConst <- max(nSampConst, 1)
		if (nSampConst < 1)
		{
			# (the local value is used in the MCMC cycles: with 0, the loop
			# for (i2 in 1:0) made two constant-parameter steps)
			nSampConst <- 1
			sienaMessage("nSampConst increased to 1.\n")
		}
		class(z) <- "sienaBayesFit"
		attr(z, "version") <- packageDescription(pkgname, fields = "Version")
		z$correctSigma <- 0

		ctime1 <- proc.time()
		if ((ctime1-ctime)[3] > 10)
		{
			sienaMessage(round((ctime1-ctime)[3]),' seconds elapsed\n')
		}

		# Pre-warming phase
		bgain <- initfgain
		accepts.earlier <- 10
		# (for priorSigmaFromPrewarm) sum of the covariance matrices between
		# the groups of the varying parameters, at the end of each cycle
		prewarmCov <- NULL
		prewarmN <- 0
		for (ii in seq_len(nprewarm))
		{
			MCMCcycle(nrunMH=nrunMHBatches, nSampVar=nSampVarying,
								nSampCons=nSampConst, nSampRate=nSampRates,
								bgain=bgain)
			if (priorSigmaFromPrewarm && (z$nGroup >= 2) && (z$p1 > 0))
			{
				Thetas <- bayesGroupParameters(z)[, varyingSelection(),
					drop=FALSE]
				prewarmCov <- if (is.null(prewarmCov)) cov(Thetas) else
					prewarmCov + cov(Thetas)
				prewarmN <- prewarmN + 1
			}
			sienaMessage('Pre-warming step',ii,'(',nprewarm,')\n')
			accepts <- sum(zm$BayesAcceptances)
			sienaMessage("Accepts ",sum(accepts),"/",
				z$nGroup*nrunMHBatches,"\n")
			if (max(accepts, accepts.earlier) <= 0)
			{
				break
			}
			accepts.earlier <- accepts
			flush.console()
		}
		sienaMessage('end of pre-warming\n')
		if (priorSigmaFromPrewarm)
		{
			setPriorSigmaFromPrewarm(prewarmCov, prewarmN)
		}
		ctime3p<- proc.time()
		if ((ctime3p-ctime1)[3] > 10)
		{
			sienaMessage('pre-warming took', round((ctime3p-ctime1)[3]),'seconds elapsed.\n')
		}
		flush.console()

		# Determine multiplicative constants for proposal distribution
		# (Step 27: adapted during prewarming and warming; improveMH only if
		# nImproveMH > 0)
		if (nImproveMH > 0)
		{
			improveMH(totruns=nImproveMH, target=targetMHProb)
		}
		if (z$adsChains > 1)
		{
			# the population of adaptive direction sampling
			adsStart()
		}
		ctime2<- proc.time()
		if ((ctime2-ctime1)[3] > 10)
		{
			sienaMessage('improveMH', round((ctime2-ctime1)[3]),' seconds elapsed for improveMH.\n')
		}
		flush.console()
	}
	else #	(!is.null(prevBayes))
	{
		if (!is.null(prevAns))
		{
			stop('Do not use a prevAns and a prevBayes object simultaneously.')
		}
		if (inherits(prevBayes, "sienaBayesFit"))
		{
				sienaMessage("Continuation from earlier multi_siena result",
					deparse(substitute(prevBayes)),".\n\n")
		}
		else
		{
			warning(deparse(substitute(prevBayes)),
						"is not a sienaBayesFit object.")
			stop("Do not use this object for prevBayes.")
		}
		zm <- list()
		zsmall <- list()
		z <- prevBayes
		# an earlier population of adaptive direction sampling: the final
		# states of its chains and its gamma factors; then its ads fields go
		prevAds <- list(states=prevBayes$adsFinalStates,
			gammaFactor=prevBayes$adsGammaFactor)
		for (nm in grep("^ads", names(z), value=TRUE))
		{
			z[[nm]] <- NULL
		}
		z$adsChains <- adsChains
		z$adsGammaValue <- control_mcmc[["adsGamma", exact=TRUE]]
		z$adsRandomGamma <- isTRUE(control_mcmc[["adsGammaRandom", exact=TRUE]])
		z$newProposalFromPrev <- newProposalFromPrev

		if ((nrunMHBatches != z$nrunMHBatches) & (nrunMHBatches >= 2))
		{
			z$nrunMHBatches <- nrunMHBatches
			sienaMessage("nrunMHBatches changed to ", nrunMHBatches, ".\n")
		}
		if ((nSampVarying != z$nSampVarying) & (nSampVarying >= 1))
		{
			z$nSampVarying <- nSampVarying
			sienaMessage("nSampVarying changed to ", nSampVarying, ".\n")
		}
		if ((nSampRates != z$nSampRates) & (nSampRates >= 0))
		{
			z$nSampRates <- nSampRates
			sienaMessage("nSampRates changed to ", nSampRates, ".\n")
		}
		if ((nSampConst != z$nSampConst) & (nSampConst >= 1))
		{
			z$nSampConst <- nSampConst
			sienaMessage("nSampConst changed to ", nSampConst, ".\n")
		}
		if ((nImproveMH != z$nImproveMH) & (nImproveMH >= 1))
		{
			z$nImproveMH <- nImproveMH
			sienaMessage("nImproveMH changed to ", nImproveMH, ".\n")
		}
		flush.console()

		esv <- eigen(z$priorSigma)$values
		if (min(esv) <= 0)
		{
			message('The matrix priorSigma is not positive definite.')
			dS <- diag(z$priorSigma)
			if (min(dS) <= 0)
			{
				message('Its diagonal elements are not all positive.')
				stop('Incorrect priorSigma for prevBayes object.')
			}
			message('Off-diagonal values are set to 0.')
			pS <- matrix(0, dim(z$priorSigma)[1], dim(z$priorSigma)[1])
			diag(pS) <- dS
			z$priorSigma <- pS
		}
		z$correctSigma <- 0
	}

	if (is.null(prevBayes))
	{
		# Warming phase
		bgain <- initfgain
		# (Step 27) the draws of the first half of the warming phase give new
		# proposal covariance matrices; then the scale factors are adapted
		# further during the second half
		halfWarm <- ceiling(nwarm/2)
		# seq_len: with nwarm = 0 there is no warming (1:0 ran two steps)
		for (ii in seq_len(nwarm))
		{
			collecting <- (ii <= halfWarm)
			MCMCcycle(nrunMH=nrunMHBatches, nSampVar=nSampVarying,
								nSampCons=nSampConst, nSampRate=nSampRates,
								bgain=bgain)
			if (ii == halfWarm)
			{
				collecting <- FALSE
				updateProposalCov()
			}
			z$iimain <- ii
			storeData()
			if (storeScores)
			{
				scores <- bayesScores(z)
				etaScores <- rowSums(scores[!z$basicRate,,drop=FALSE])
				z$ThinnedScores[z$iimain, ] <- etaScores
			}
			sienaMessage('Warming step',ii,'(',nwarm,')\n')
			sienaMessage("Accepts ",sum(zm$BayesAcceptances),"/",
				z$nGroup*nrunMHBatches,"\n")
			flush.console()
		}
		sienaMessage('end of warming\n')
		ctime3<- proc.time()
		if ((ctime3-ctime2)[3] > 10)
		{
			sienaMessage('warming took', round((ctime3-ctime2)[3]),'seconds elapsed for warming.\n')
		}
		flush.console()

		sienaMessage('Parameter values after warming up\n')
		for (i in (1:z$nGroup))
		{
			sienaMessage(i,". ")
			byM(thetaMati(i))
		}
		sienaMessage('\n')
		ctime1 <- proc.time()
		if (nImproveMH > 0)
		{
			sienaMessage('Second ')
			improveMH(totruns=nImproveMH, target=targetMHProb)
		}
		# the proposals are fixed in the main phase
		adaptScales <- FALSE
		if (z$adsChains > 1)
		{
			adsTuned(copy=(nImproveMH > 0))
		}
		ctime4<- proc.time()
		if ((ctime4-ctime1)[3] > 10)
		{
			sienaMessage('Second improveMH', round((ctime4-ctime1)[3]),'seconds elapsed for second improveMH.\n')
		}
		flush.console()
	}
	else # (!is.null(prevBayes))
	{ # what remains to be done of the initialization
		nwarm <- 0
		z$nwarm <- 0
		z$nmain <- nmain
		createStores()
		z$Phase <- 1

		algo$maxlike <- TRUE
		algo$FRANname <- "maxlikec"

		z$print <- FALSE
		z$int <- 1
		# With nbrNodes >= 2 the groups and periods run in threads
		# (bayesChainSteps, bayesLoglik), not in processes by period.
		z$int2 <- 1
		z$cl <- NULL
		z$bayesThreads <- if (nbrNodes > 1) as.integer(nbrNodes) else NULL
		algo$cconditional <-  FALSE
		if (!is.null(algo$randomSeed))
		{
			set.seed(algo$randomSeed)
		}
		else
		{
			# a seed from the user's random number stream, so that set.seed()
			# before the call makes the results reproducible (the user's
			# .Random.seed was removed here)
			newseed <- trunc(runif(1) * 1000000)
			set.seed(newseed)  ## get R to create a random number seed for me.
		}
		ctime4<- proc.time()
		prevThetaMat <- z$thetaMat
		z$FRAN <- getFromNamespace(algo$FRANname, pkgname)
		z <- initializeFRAN(z, algo, data=data, effects=effects,
				prevAns=NULL, initC=FALSE)
		sienaMessage('back in multi_siena\n')
		z$thetaMat <- prevThetaMat
		initProposals()

		# Note: all parameter values are taken from prevBayes,
		# but this does not contain the likelihood chains at the lowest level.
		# Therefore some burn-in is offered to make the lowest level correspond
		# to current parameter values.
		# The number 3 seems a reasonable choice.
		if (z$adsChains > 1)
		{
			# The population: the chains of an earlier population continue
			# where they ended; further chains start from the last state plus
			# a normal perturbation with the posterior covariance matrix of
			# prevBayes (main phase; all chains if it was a population).
			nfirstPrev <- if (is.null(prevBayes$nwarm)) 1 else
				prevBayes$nwarm + 1
			ntotPrev <- max(which(!is.na(prevBayes$ThinParameters[,1,1])))
			rowsPrev <- nfirstPrev:ntotPrev
			ridge <- function(S) S + diag(1e-10, nrow(S))
			groupCov <- lapply(1:z$nGroup, function(i)
				{
					# elements of ThinParameters: bayesGroupSlots (the non-NA
					# columns of thetaMat, if all groups have all periods)
					slotCols <- bayesGroupSlots(z, i)
					ok <- !is.na(slotCols)
					idx <- which(ok)[z$set1[slotCols[ok]]]
					m <- matrix(prevBayes$ThinParameters[rowsPrev, i, idx],
						length(rowsPrev))
					# in the proposal coordinates: log for the rates
					rateCols <- z$basicRate[slotCols[idx]]
					m[, rateCols] <- log(m[, rateCols])
					ridge(cov(m))
				})
			etaCov <- if (any(z$set2)) ridge(cov(matrix(
				prevBayes$ThinPosteriorEta[rowsPrev, ], length(rowsPrev)))) else
				NULL
			adsStart(groupCov, etaCov, prevAds$states)
		}
		sienaMessage('warm up lowest level')
		for (ii in 1:3)
		{
			# (change = FALSE: the usual cycle, for each chain)
			for (k in seq_len(max(1, length(adsState))))
			{
				if (!is.null(adsState)) {adsLoad(k)}
				MCMCcycle(nrunMH=nrunMHBatches, nSampVar=nSampVarying,
						nSampCons=nSampConst, nSampRate=nSampRates,
						bgain=0.0, change=FALSE)
				if (!is.null(adsState)) {adsSave(k)}
			}
			if (!is.null(adsState)) {adsLoad(1)}
		}
		sienaMessage('\nend of warming up lowest level\n')

		if (newProposalFromPrev)
		{
		# effects0 defined as in initializeBayes,
		# used for determining which groupwise parameters are needed.
		# This is the same for all groups, therefore group 1 is used.
			oPS <- attr(effects, "onePeriodSde")
			if (is.null(oPS)){oPS <- FALSE}
			effects0 <- make_specification(data[[1]],
						nintn=numberIntn(effects), behNintn=numberBehIntn(effects),
						onePeriodSde=oPS)
		# projectEffects copies the model specification,
		# except for the basic rate effects for other groups,
		# and it fixes non-random effects;
		# it also copies estimated values, which is superfluous here but does no harm.
			effects0 <- projectEffects(effects0,effects,z$initialResults,1)
			if (is.null(prevBayes$nwarm))
			{
				nfirst <- 1
			}
			else
			{
				nfirst <- prevBayes$nwarm + 1
			}
			ntot <- max(which(!is.na(prevBayes$ThinParameters[,1,1])))
			if (z$p2 > 0)
			{
				z$proposalC0eta <-
					covtrob(prevBayes$ThinPosteriorEta[nfirst:ntot,, drop=FALSE])
			}
			z$proposalCov <- lapply(1:z$nGroup, function(i){
				if (isTRUE(z$anyLatent))
				{
					# (Step 28) the group's own varying parameters
					slotCols <- bayesGroupSlots(z, i)
					ok <- !is.na(slotCols)
					idx <- which(ok)[z$set1[slotCols[ok]]]
				}
				else
				{
					idx <- !effects0$fix[effects0$include]
				}
				covtrob(apply(prevBayes$ThinParameters[nfirst:ntot,i,
														idx, drop=FALSE],
								c(1,3), function(x)x))})
# the inner apply is used here to get rid of the middle dimension i;
# this dimension is retained because of the drop=FALSE,
# and this is necessary because the third coordinate might have just one value
# (which will hardly occur in practice...)
			scf <- (2.38^2)/z$TruNumPars
# theoretically optimal value according to Roberts & Rosenthal, 2001
# Also see page 99 (in chapter by Rosenthal) of the Chapman & Hall
# Handbook of Markov Chain Monte Carlo, 2011.
# Until RSienaTest version 1.2-25, the scale factors were initialized
# at 2.38/sqrt(z$TruNumPars); but this should be (2.38^2)/z$TruNumPars,
# because they are applied to the variance.
			z$scaleFactors <- rep(scf, z$nGroup)
			if (z$p2 > 0)
			{
				z$scaleFactorEta <- (2.38^2)/z$p2
			}
			else
			{
				z$scaleFactorEta <- 1
			}
			z$scaleFactor0 <- z$scaleFactorEta
			# (Step 27) to the coordinates with log rates; Cholesky factors
			z$proposalLogRates <- FALSE
			proposalToLogRates()
			setProposalChol()
			ctime01 <- proc.time()
			if (nImproveMH > 0)
			{
				sienaMessage('For prevBayes ')
				improveMH(totruns=nImproveMH, target=targetMHProb)
			}
			ctime04<- proc.time()
			if ((ctime04-ctime01)[3] > 10)
			{
				sienaMessage('From prevBayes improveMH', round((ctime04-ctime01)[3]),'seconds elapsed.\n')
			}
			flush.console()
		}
		needGamma <- FALSE
		if (z$adsChains > 1)
		{
			# all chains get the scale factors of the first
			adsTuned()
			if (is.null(z$adsGammaValue))
			{
				if (!is.null(prevAds$gammaFactor))
				{
					# the gamma factors adapted in the earlier population
					z$adsGammaFactor <- prevAds$gammaFactor
				}
				else
				{
					needGamma <- TRUE
				}
			}
		}
		# No warming phase here: the scale factors (if not by improveMH)
		# and gamma (if not from an earlier population) are adapted during
		# 5 cycles that are not stored, then fixed.
		if ((nImproveMH <= 0) || needGamma)
		{
			sienaMessage('adapting the proposals')
			adaptScales <- (nImproveMH <= 0)
			adsAdapting <- needGamma
			for (ii in 1:5)
			{
				MCMCcycle(nrunMH=nrunMHBatches, nSampVar=nSampVarying,
					nSampCons=nSampConst, nSampRate=nSampRates, bgain=0.0)
			}
			adaptScales <- FALSE
			adsAdapting <- FALSE
			sienaMessage('\n')
		}
		if (z$adsChains > 1)
		{
			adsAcceptsStored <- z$adsAccepts
			adsProposalsStored <- z$adsProposals
		}
		else
		{
			z$adsChains <- 1L
		}
	}

	# Phase 1-2-3 only relevant for incidentalBasicRates.
	# (These were computed only in the warming branch above, so that with
	# prevBayes the main phase stopped with "object 'endPhase1' not found";
	# nwarm and nmain are the same here as there.)
	endPhase1 <- nwarm + round(nmain/5)
	endPhase2 <- nwarm + round(4*nmain/5)

	z$OK <- FALSE
	if (saveFreq >= 2)
	{
		savePartial()
	}

	# Main iterations
	# Phase 1-2-3 only relevant for incidentalBasicRates
	# Phase 1
	bgain <- initfgain
	for (ii in (z$nwarm+1):endPhase1)
	{
		MCMCcycle(nrunMH=nrunMHBatches, nSampVar=nSampVarying,
								nSampCons=nSampConst,
								nSampRate=nSampRates, bgain=bgain)
		z$iimain <- ii
		storeData()
		if (storeScores)
		{
			scores <- bayesScores(z)
			etaScores <- rowSums(scores[!z$basicRate,,drop=FALSE])
			z$ThinnedScores[z$iimain, ] <- etaScores
		}
		sienaMessage('main', ii, '(', nwarm+nmain, ')')

		reportMuSigma(ii, 2)
		sienaMessage("\n")
		sienaMessage('main', ii, '(', nwarm+nmain, ')',
			" Accepts ",sum(zm$BayesAcceptances),"/",
				z$nGroup*nrunMHBatches,"\n")
#	cat("thetaMat = \n")
#	print(round(z$thetaMat,2))
#		cat("\n")
		flush.console()
#		scores.ans.last <- t(zm$ans.last$fra) # the scores a z$pp by z$nGroups matrix
#		dfra.ans.last <- zm$ans.last$dff # the Hessian a sparse z$pp by z$pp matrix
		# save intermediate results
		if (saveFreq >= 2)
		{
			if (ii %% saveFreq == 0)
			{
				savePartial()
			}
		}
	}

#	cat("thetaMat = \n")
#	print(round(z$thetaMat,2))
	flush.console()

	# Phase 2
	for (ii in (endPhase1+1):endPhase2)
	{
		bgain <- initfgain*exp(-gamma*log(ii-endPhase1+1)) # only relevant for incidentalBasicRates
		MCMCcycle(nrunMH=nrunMHBatches, nSampVar=nSampVarying,
								nSampCons=nSampConst,
								nSampRate=nSampRates, bgain=bgain)
		z$iimain <- ii
		storeData()
		if (storeScores)
		{
			scores <- bayesScores(z)
			etaScores <- rowSums(scores[!z$basicRate,,drop=FALSE])
			z$ThinnedScores[z$iimain, ] <- etaScores
		}
		sienaMessage('main', ii, '(', nwarm+nmain, ')')
		reportMuSigma(ii, 3)
		sienaMessage("\n")
		sienaMessage('main', ii, '(', nwarm+nmain, ')',
			" Accepts ",sum(zm$BayesAcceptances),"/",
				z$nGroup*nrunMHBatches,"\n")
#		print(round(z$SigmaTemp,4))
#		cat("thetaMat = \n")
#		print(round(z$thetaMat,2))
#		cat("\n")
		flush.console()
		# save intermediate results
		if (saveFreq >= 2)
		{
			if (ii %% saveFreq == 0)
			{
				savePartial()
			}
		}
	}

	# Process results Phase 2.
	prop <- 0.2
	partPhase2 <- floor((prop*endPhase1 + (1-prop)*endPhase2) + 1)
	if (z$incidentalBasicRates)
	{
	# Average the rate parameters over the last half of Phase 2
		for (group in 1:z$nGroup)
		{
			# (Step 29, potential bug 19) paired by variable and period
			m <- bayesRateMap(z, group)
			z$thetaMat[group, m$cols] <-
				colMeans(z$ThinParameters[partPhase2:endPhase2, group,
					m$slots, drop=FALSE], dims=1)
		}
	}

	reportMuSigma(ii, 3)
	sienaMessage("\n")
	flush.console()
	# only if asked for, as the other saves (saveFreq <= 1: no file)
	if (saveFreq >= 2)
	{
		savePartial()
	}

# Phase 3
	for (ii in (endPhase2+1):(nwarm+nmain))
	{
		MCMCcycle(nrunMH=nrunMHBatches, nSampVar=nSampVarying,
								nSampCons=nSampConst,
								nSampRate=nSampRates, bgain=0.000001)
		z$iimain <- ii
		storeData()
		if (storeScores)
		{
			scores <- bayesScores(z)
			etaScores <- rowSums(scores[!z$basicRate,,drop=FALSE])
			z$ThinnedScores[z$iimain, ] <- etaScores
		}
		sienaMessage('main', ii, '(', nwarm+nmain, ')')
		reportMuSigma(ii, 3)
		sienaMessage("\n")
#		flush.console()
		sienaMessage('main', ii, '(', nwarm+nmain, ')',
			" Accepts ",sum(zm$BayesAcceptances),"/",
			z$nGroup*nrunMHBatches,"\n")
		# save intermediate results
		if (saveFreq >= 2)
		{
			if (ii %% saveFreq == 0)
			{
				savePartial()
			}
		}
	}

# Process results of Phase 3
	ctime7<- proc.time()
	if ((ctime7-ctime)[3] > 10)
	{
		sienaMessage('Total time elapsed ',round((ctime7-ctime)[3]),'seconds.\n')
	}
	if (z$adsChains > 1)
	{
		# the final states of the chains (for prevBayes), and the results
		# of all chains together
		z$adsFinalStates <- lapply(1:z$adsChains, function(k)
			adsState[[k]]$z[c("thetaMat", "muTemp", "SigmaTemp",
				if (isTRUE(z$anyLatent)) "latent")])
		adsStack()
	}
	z$theta <- averageTheta(z)
	
    f <- FRANstore()
    f$pModel <- NULL
    f$pData <- NULL
    z$f$myeffects <- lapply(z$f$myeffects, function(x){x$effectPtr <- NULL;x})
    FRANstore(NULL) ## clear the stored object

	z$FRAN <- NULL
	z$gmm <- FALSE

	if (storeScores)
	{
		colnames(z$ThinnedScores) <- z$requestedEffects$effectName[!z$basicRate]
	}
	rm(zsmall)
	rm(zm)
	if (z$correctSigma > 0)
	{
		message('corrections of the covariance matrix to keep eigenvalues larger than ', delta,
		 ' were necessary in ', z$correctSigma, 'cases.')
	}
	class(z) <- "sienaBayesFit"
	attr(z, "version") <- packageDescription(pkgname, fields = "Version")

#	if (!storeAll)
#	{
#		z$acceptances <- NULL
#		z$candidates <- NULL
#	}
	z$OK <- TRUE
	z
} # end multi_siena


##@initializeBayes algorithms do set up for Bayesian model
initializeBayes <- function(data, effects, algo, 
						control_mcmc,
						priorMeanEta, priorSigEta, priorMu, priorSigma, priorDf, priorKappa,
						priorRatesFromData, reductionFactor,
						prevAns, usePrevOnly, nbrNodes,
						silentstart, clusterType=c("PSOCK", "FORK"),
						initialEstimation="global")
{
	##@precision internal initializeBayes invert z$covtheta
	## avoiding some inversion problems
	## for MoM estimates only
	precision <- function(z)
	{
		## require(MASS)
# Perhaps think of	t(z$dfrac) %*% ginv(z$msfc) %*% z$dfrac
# But the ...c versions are corrected and have identity rows/columns
# for fixed parameters. This correction is not to be employed here.
		# (without a global or groupwise siena(): the precision matrix made
		# by bayesStartGroups)
		if (!is.null(z$prec))
		{
			return(z$prec)
		}
		t(z$dfra) %*% MASS::ginv(z$msf) %*% z$dfra
	}#end precision in initializeBayes

	## start initializeBayes
	## initialize
	if ((!inherits(data,"siena")) && (!inherits(data,"sienadata")))
	{stop("The data is not a valid siena object.")}
	
	priorPrecFactor <- control_mcmc$priorPrecFactor
	initgainGlobal <- control_mcmc$initgainGlobal
	initgainGroupwise <- control_mcmc$initgainGroupwise 
	initML <- control_mcmc$initML					
	gamma <- control_mcmc$gamma
	delta <- control_mcmc$delta 
	nmain <- control_mcmc$nmain 
	nprewarm <- control_mcmc$nprewarm 
	nwarm <- control_mcmc$nwarm
	incidentalBasicRates <- control_mcmc$incidentalBasicRates
	
	allDistances <- lapply(seq_along(data),
		function(i){lapply(data[[i]]$depvars, function(y){attr(y,'distance')})})
	# long format: the groups may have different numbers of periods
	distTab <- do.call(rbind, lapply(seq_along(data), function(i){
		d <- unlist(allDistances[[i]])
		data.frame(group=i, name=names(d), dist=unname(d))}))

	if (min(distTab$dist) <= 0)
	{
		message('In some groups, there is no change for a dependent variable.')
		message('This is not allowed.')
		dist.check <- 3
		wh <- distTab[distTab$dist <= dist.check, ]
		wh <- wh[order(match(wh$name, unique(distTab$name)), wh$group), ]
		message('The following shows the dependent variables and periods')
		message('for which there are less than',dist.check+1, 'changes: ')
		sienaPrint(matrix(c(wh$group, wh$name, wh$dist), ncol=3,
				dimnames=list(rep('', nrow(wh)),
					c('group', 'depvar/period', '# changes'))), quote=FALSE)
		message('In any case, there should be no groups with 0 changes.')
		stop('No change in some variable: Adapt the data set.')
	}

	imp.change <- lapply(data, checkImpossibleChanges)
	if (sum(unlist(imp.change)) > 0)
	{
		message('For some groups, there are impossible changes;')
		message('This occurs for groups\n', paste(which(sapply(imp.change,
						function(ic){(sum(ic) > 0)})), ' '))
		message('This is not permitted for likelihood-based estimation')
		stop('Impossible changes in some variable: Adapt the data set.')
	}

	if (!is.null(algo$MaxDegree))
	{
		message('The MaxDegree option is not implemented for likelihood-based estimation')
		stop('Do not use MaxDegree.')
	}
	# One group: no variation between groups, so no distinction between
	# randomly varying and non-varying parameters. All estimated parameters
	# get the prior N(priorMu, priorSigma), and are sampled together
	# (sampleVaryingParameters); there are no eta parameters.
	oneGroup <- length(data) == 1
	if (oneGroup)
	{
		effects$randomEffects[effects$fix & !effects$basicRate] <- FALSE
		if (!is.null(priorSigEta) || !is.null(priorMeanEta))
		{
			message("With one group there are no non-varying parameters: ",
				"priorMeanEta and priorSigEta are not used; ",
				"priorMu and priorSigma are the prior of all parameters.")
			priorSigEta <- NULL
			priorMeanEta <- NULL
		}
		effects$randomEffects[effects$include & !effects$fix &
			!effects$basicRate] <- TRUE
	}
	numberFixed <- sum((!effects$randomEffects) & effects$include &
				(!effects$fix) & (!effects$basicRate))
	# (Step 29) the rates of the group with the most rates (the reference
	# group, Step 28); before, those of group 2, which differ when the groups
	# have different numbers of periods (and are none with only one group,
	# although p1 then includes the rates of that group)
	ratesPerGroup <- tapply(effects$basicRate & effects$include & (!effects$fix),
		effects$group, sum)
	numberRandom <- sum(effects$randomEffects & effects$include & (!effects$fix)) +
		max(ratesPerGroup)
	# with incidentalBasicRates the rates are not in priorMu / priorSigma (as
	# p1 below); before, these checks counted them, so that no priorMu could
	# pass both
	if (incidentalBasicRates)
	{
		numberRandom <- numberRandom - max(ratesPerGroup)
	}
	if (!is.null(priorSigEta))
	{
		if (any(priorSigEta[!is.na(priorSigEta)] == 0))
		{
			message("priorSigEta is given as ", priorSigEta,
				"; this contains zeros, which is not allowed.\n")
			stop("priorSigEta contains a zero.\n")
		}
		if (length(priorSigEta) != numberFixed)
		{
			message("priorSigEta was specified with length ", length(priorSigEta))
			message("However, the model specification contains ", numberFixed,
				" fixed effects.")
			stop("priorSigEta is not of the correct length.")
		}
		if (is.null(priorMeanEta))
		{
			priorMeanEta <- 0*priorSigEta
		}
		if (length(priorMeanEta) != length(priorSigEta))
		{
			sienaMessage("priorSigEta was specified with length ", length(priorSigEta),'\n')
			sienaMessage("priorMeanEta was specified with length ", length(priorMeanEta),'\n')
			stop("priorSigEta and priorMeanEta must have the same length.")
		}
	}
	if (!is.null(priorMu))
	{
		if (any(is.na(priorMu)))
		{
			stop("priorMu was given, but contains missing values.")
		}
		if (length(priorMu) != numberRandom)
		{
			message("priorMu was specified with length ", length(priorMu))
			message("However, the model specification contains ", numberRandom,
				" randomly varying effects.")
			stop("priorMu is not of the correct length.")
		}
	}
	if (!is.null(priorSigma))
	{
		if (any(is.na(priorSigma)))
		{
			stop("priorSigma was given, but contains missing values.")
		}
		if (!all(dim(priorSigma) == c(numberRandom, numberRandom)))
		{
			message("priorSigma was specified with dimensions ",
			dim(priorSigma))
			message("However, the model specification contains", numberRandom,
				"randomly varying effects.")
			stop("priorSigma is not of the correct dimensions.")
		}
	}

	Report(openfiles=TRUE, type="n") #initialize with no file
	z  <-  NULL

	z$Phase <- 1
	z$Deriv <- FALSE
	z$FinDiff.method <- FALSE
	z$maxlike <- TRUE
	algo$maxlike <- TRUE
	algo$FRANname <- "maxlikec"
	z$print <- FALSE
	z$int <- 1
	# With nbrNodes >= 2 the groups and periods run in threads
	# (bayesChainSteps, bayesLoglik), not in processes by period.
	z$int2 <- 1
	z$mult <- algo$mult
	if (algo$prML == 2)
	{
		z$pridg <-  0.05   # insert diagonal
		z$prcdg <-  0.05   # cancel diagonal
		z$prper <-  0      # permute
		z$pripr <-  0.3    # insert permute (CCP)
		z$prdpr <-  0.3    # delete permute (CCP)
		z$prirms <- 0.05   # insert random missing
		z$prdrms <- 0.05   # delete random missing
	} # else the default will be used.
	algo$cconditional <-  FALSE
	startupSkip <- FALSE
	if (!is.null(algo$randomSeed))
	{
		set.seed(algo$randomSeed)
		##seed <- algo$randomSeed
	}
	else
	{
		# a seed from the user's random number stream, so that set.seed()
		# before the call makes the results reproducible (the user's
		# .Random.seed was removed here)
		newseed <- trunc(runif(1) * 1000000)
		set.seed(newseed)  ## get R to create a random number seed for me.
		##seed <- NULL
	}
	# ensure that all basic rates are varying between groups
	effects$randomEffects[effects$basicRate] <- rep(TRUE,sum(effects$basicRate))
	# note: this change is made only within function initializeBayes

	## Determine starting values and covariance matrices
	## for proposal distributions.
	# Starting values are obtained from MoM estimates.
	# First under the assumption that all parameters are the same.
	# Number of groups:
	if (inherits(data,"sienaGroup"))
	{
		ngroups <- length(data)
	}
	else
	{
		ngroups <- 1
	}
	if (ngroups >= 2)
	{
	# Check that the groups do not differ with respect to uponly or downonly
	# for some of the dependent variables, without allowOnly being set to FALSE.
	# This would lead to different numbers of effects between groups.
		for (j in seq_along(data[[1]]$depvars))
		{
			# unlist: the attributes have one value per period, and the
			# groups may have different numbers of periods
			attrAll <- function(a) unlist(lapply(1:ngroups,
						function(i){attr(data[[i]]$depvars[[j]], a)}))
			diverse <- (any(attrAll("uponly")) && !all(attrAll("uponly")))
			diverse <- diverse ||
					(any(attrAll("downonly")) && !all(attrAll("downonly")))
			if (diverse && any(attrAll("allowOnly")))
			{
			message("\nThere is heterogeneity between the groups with respect to")
			message("\ngoing up only, or down only, for dependent variable ",
					attr(data[[1]]$depvars[[j]], "name"))
			message("Define this variable in as_dependent_rsiena() for all groups ",
				"with allowOnly=FALSE.")
			stop("allowOnly=FALSE should be set in as_dependent_rsiena().")
			}
		}
	}

	if (incidentalBasicRates)
	{
		priorRatesFromData <- 0
	}

	if (ngroups <= 1 && initialEstimation == "groups")
	{
		# one group: the groupwise estimate is the global one
		initialEstimation <- "global"
		if (is.list(prevAns) && !inherits(prevAns, "sienaFit"))
		{
			prevAns <- prevAns[[1]]
		}
	}
	if (initialEstimation != "global")
	{
		# starting values without siena() for all groups together:
		# from siena() for each group separately, or from the initial values
		startupGlobal <- bayesStartGroups(data, effects, algo,
			initialEstimation=initialEstimation,
			prevAnsList=if (is.list(prevAns) &&
				!inherits(prevAns, "sienaFit")) prevAns else NULL,
			initgainGlobal=initgainGlobal, nbrNodes=nbrNodes,
			silentstart=silentstart, clusterType=clusterType)
		z$groupEstimates <- startupGlobal$groupEstimates
		prevAns <- NULL
	}
	else
	{
	# Short specification for initial multigroup model.
	# initgainGlobal <= 0: no phase 2 (nsub = 0). This branch used to make
	# an algorithm object that was not used, so that siena() below stopped
	# with "object 'startup_model' not found".
	if (initgainGlobal <= 0)
	{
		nsub <- 0
	}
	else
	{
		nsub <- 2
		if (!is.null(prevAns))
		{
			if ((usePrevOnly) &
				(dim(prevAns$requestedEffects)[1] == sum(effects$include)) &
				!prevAns$x$cconditional)
			{
				e1 <- prevAns$requestedEffects[prevAns$requestedEffects$include,]
				e2 <- effects[effects$include,]
				if (all(e1$name == e2$name) & all(e1$shortName == e2$shortName) &
					all(e1$type == e2$type) & all(e1$effect1 == e2$effect1) &
					all(e1$effect2 == e2$effect2) &
					all(e1$effect3 == e2$effect3) &
					all(e1$interaction1 == e2$interaction1) &
					all(e1$interaction2 == e2$interaction2) &
					all(e1$parm == e2$parm))
				{
					nsub <- 0
					if (prevAns$n3 >= 500)
					{
						startupSkip <- TRUE
					}
					else
					{
						message('prevAns is given with low value of n3.\n')
					}
				}
				else
				{
					message('prevAns does not have same specification.\n')
				}
			}
			else
			{
				message('prevAns does not have same number of effects.\n')
			}
		}
	}
	startup_model <- set_model_saom(modelType = algo$modelType,
					behModelType = algo$behModelType,
					MaxDegree=algo$MaxDegree,
					Offset=algo$universalOffset)
	startup_algo <- set_algorithm_saom(n3=500, nsub=nsub, cond=FALSE,
					firstg=initgainGlobal, seed=algo$randomSeed)
	startup_out <- set_output_saom(lessMem = TRUE)
	sienaMessage("Estimate initial global parameters\n")
	if (is.null(prevAns))
	{
		startupGlobal <- siena(data=data, effects=effects,
							control_model=startup_model, 
							control_algo=startup_algo, 
							control_out=startup_out,
							thetaBound=Inf, batch=TRUE, silent=silentstart,
							nbrNodes=nbrNodes,
							clusterType=clusterType)
	}
	else
	{
		if (startupSkip)
		{
			startupGlobal <- prevAns
# to allow "prevAns" to have a different specification of random effects than "effects":
			startupGlobal$requestedEffects[startupGlobal$requestedEffects$include,
							'randomEffects'] <- effects[effects$include,'randomEffects']
		}
		else
		{
			startupGlobal <- siena(data=data, effects=effects,
							control_model=startup_model, 
							control_algo=startup_algo, 
							control_out=startup_out,
							thetaBound=Inf, batch=TRUE, silent=silentstart,
							nbrNodes=nbrNodes,
							clusterType=clusterType, prevAns=prevAns)
		}
	}
	sienaMessage("Initial global estimates\n")
	sienaPrint(startupGlobal)
	} # end else (initialEstimation == "global")
	# (as print.sienaFit returned it)
	z$initialResults <- startupGlobal
	if (is.null(z$initialResults$thetaFromFile))
	{
		z$initialResults$thetaFromFile <- FALSE
	}
	z$initialResults$sf <- NULL
	z$initialResults$scores <- NULL
	sienaMessage('\n')
	if (inherits(startupGlobal, "sienaFit"))
	{
		effects <- update_theta(effects, startupGlobal)
	}
	else
	{
		effects$initialValue[effects$include] <- startupGlobal$theta
	}
	z$initialGlobalEstimates <- effects[effects$include,]
	sienaMessage("\nmaximum initial global estimate is ",
		max(abs(startupGlobal$theta), na.rm=TRUE), "\n")
	sienaMessage("\nmaximum initial global estimate for non-fixed non-basic rate effects is ",
		max(abs(startupGlobal$theta[(!effects$basicRate&!effects$fix)[effects$include]]), na.rm=TRUE) , "\n")
	if (max(abs(startupGlobal$theta[(!effects$basicRate&!effects$fix)[effects$include]]), na.rm=TRUE) > 40)
	{
		message("\nThe initial global estimates are")
		sienaPrint(startupGlobal$theta)
		message("\nThe largest absolute value is ",
				max(abs(startupGlobal$theta), na.rm=TRUE),
				"\nwhich is too large for good operation of this function.\n",
				"\nAdvice: use a smaller value of initgainGlobal;\n",
				"or, if possible, first estimate a multi-group project using siena\n",
				"and use this as prevAns in multi_siena with initgainGlobal=0.\n")
		save(startupGlobal, file="startupGlobal.RData")
		message("startupGlobal saved.")
		stop("Divergent initial estimate.")
	}
# some checks
	if (with(startupGlobal$requestedEffects, any(fix&type=='rate')))
	{
		if (with(startupGlobal$requestedEffects[startupGlobal$requestedEffects$type=='rate',], !all(fix)))
		{
			sienaPrint(startupGlobal$requestedEffects)
			stop('Either all, or no rate effects should be fixed.')
		}
		if (incidentalBasicRates)
		{
			stop('Fixed rate effects cannot be combined with incidentalBasicRates.')
		}
		if (priorRatesFromData >= 0)
		{
			warning('Rate parameters are fixed; priorRatesFromData changed to -1.')
			priorRatesFromData <- -1
		}
	}
	else
	{
		if (priorRatesFromData < 0)
		{
			warning('Rate parameters are not fixed, but priorRatesFromData is less than 0???')
		}
	}
	if (with(startupGlobal$requestedEffects, any(fix&randomEffects&(!basicRate))))
	{
		sienaPrint(startupGlobal$requestedEffects, includeRandoms=TRUE)
		stop('Fixed effects should not be random.')
	}

	# some definitions.

	# Largest acceptable variance for proposal distribution rate parameters
	# on the trafo scale; note that this is before scaling by scaleFactors
	rateVarScale <- 0.25
	# Note that groupwise covtheta might sometimes be singular small groups.
	# This problem is circumvented by taking a weighted average.
	# weight for groupwise precision, relative to global precision:
	w <- 0.8

	# Groups may have different numbers of periods (Step 28): the reference
	# group is the first one with the most basic rate parameters; the rates
	# of the periods another group does not have are latent parameters.
	reqEff <- startupGlobal$requestedEffects
	nRatesGroup <- sapply(1:ngroups, function(i)
		sum(reqEff$basicRate & (reqEff$group == i)))
	refGroup <- which.max(nRatesGroup)
	# the effects of the reference group: its rates and the other effects
	inRef <- (reqEff$basicRate & (reqEff$group == refGroup)) |
		((!reqEff$basicRate) & (reqEff$group == 1))
	# rates of different groups correspond if they have the same dependent
	# variable and period (within the group)
	rateKeys <- paste(reqEff$name, reqEff$period)
	refRateKeys <- rateKeys[reqEff$basicRate & (reqEff$group == refGroup)]
	# number of parameters per group (of the reference group):
	npars <- sum(inRef)
	# requestedEffects must be used, because startupGlobal$effects
	# includes also all main effects corresponding to interactions,
	# which is not necessarily the case for startupGlobal$requestedEffects.
	# number of Dependent variables:
#	nDepvar <- length(unique(startupGlobal$requestedEffects$name))
	if (ngroups >= 2)
	{
	#	if ((startupGlobal$pp - npars)%%(ngroups-1) != 0)
		# (Step 28: groups may have different numbers of periods; before,
		# this stopped with "Not all groups have the same number of periods.")
	}
	groupObservations <- sapply(data, function(x){x$observations})
	if (sum(nRatesGroup) != sum(reqEff$basicRate))
	{
		stop("Effects object and data object do not correspond.")
	}
	# rows: the rates of the reference group; NA for periods a group does
	# not have
	rateParameters <- matrix(NA, length(refRateKeys), ngroups)
	nActors <- rep(0, ngroups)
	initialEstimates <- matrix(0, ngroups, startupGlobal$pp)
	factorsBasicRate <- matrix(0, ngroups, startupGlobal$pp)
	# Define the partition for the varying non-fixed (set1)
	# and non-varying non-fixed (set2) effects;
	# effects that are not estimated (fix) are
	# excluded from both sets.
	z$set1 <- rep(FALSE, startupGlobal$pp)
	z$set1[startupGlobal$requestedEffects$basicRate] <- TRUE
	z$set1[startupGlobal$requestedEffects$randomEffects &
				(!startupGlobal$requestedEffects$fix)] <- TRUE
	z$set2 <- !z$set1
	z$set2[startupGlobal$requestedEffects$fix] <- FALSE
	if ((priorRatesFromData < 0) || incidentalBasicRates)
	{
		z$set1[startupGlobal$requestedEffects$basicRate] <- FALSE
	}

	# Number of non-varying non-fixed parameters
	# among the z$truNumPars true parameters:
	z$p2 <- sum(z$set2)
	# Number of varying parameters among the z$truNumPars true parameters:
	if (incidentalBasicRates)
	{
		z$p1 <- npars - z$p2 - with(startupGlobal$requestedEffects,
									sum(((type == 'rate') | fix) & inRef))
	}
	else
	{
		z$p1 <- npars - z$p2 - with(startupGlobal$requestedEffects, sum(fix & inRef))
	}
	# Note that z$p1 = sum(z$set1) + (z$nGroup-1)*(number of rate parameters per group)
	# unless incidentalBasicRates

	if (any(groupObservations >= 3) & (incidentalBasicRates))
	{
		stop("There is an error in the use of incidentalBasicRates for 2 or more periods.")
# the error occurs in sampleVaryingParameters
	}

	# Some further checks of input parameters, using p1:
	# (could be put earlier, with some effort)
	if (!(is.null(priorMu)))
	{
		if (length(priorMu) != z$p1)
		{
			if (incidentalBasicRates)
			{
				message('For the incidentalBasicRates option, \n',
					'rate parameters should not be included in the prior.')
			}
			stop(paste("priorMu must have length ",z$p1))
		}
	}
	if (!is.null(priorSigma))
	{
	if (!((inherits(priorSigma,"matrix")) & all(dim(priorSigma)==c(z$p1,z$p1))))
		{
			stop(paste("priorSigma is not a matrix of dimensions",z$p1))
		}
	}

	# Determination parameters of prior distribution;
	# this specifies the defaults!
	if (is.null(priorSigEta))
	{
		z$anyPriorEta <- FALSE
		z$set2prior <- rep(FALSE, sum(z$set2))
	}
	else
	{
		z$anyPriorEta <- TRUE
		z$priorMeanEta <- priorMeanEta
		z$priorSigEta <- priorSigEta
		z$set2prior <- !is.na(priorSigEta) # The set of eta for which a prior is specified
		z$priorInfoEta <- 1/(2*priorSigEta[z$set2prior])
		z$priorMuEta <- priorMeanEta[z$set2prior]
	}
	if (is.null(priorMu))
	{
		z$priorMu <- matrix( c(0), z$p1, 1 )
		# (the prior mean 2 for the rates is set below, where
		# z$ratesInVarying is defined; here it was NULL)
	}
	else
	{
		if (length(priorMu) != z$p1)
		{
			stop(paste("priorMu must have length ",z$p1))
		}
		z$priorMu <- matrix(priorMu, z$p1, 1 )
	}
	z$priorKappa <- 0
	if (!is.null(priorKappa))
	{
		if (priorKappa > 0)
		{
			z$priorKappa <- priorKappa
		}
	}
	z$priorSigma <- diag(z$p1)
	if (!is.null(priorSigma))
	{
		if ((inherits(priorSigma,"matrix")) &
			all(dim(priorSigma)==c(z$p1,z$p1)))
		{
		z$priorSigma <- priorSigma
	}
	else
	{
		stop(paste("priorSigma is not a matrix of dimensions",z$p1))
		}
	}
	z$priorPrecFactor <- priorPrecFactor

# Now calculate the weighted mean of the estimate obtained in startupGlobal
# and the prior distributions,
# as an initial-stage approximation to the posterior mean.
# This is done only for the non-rate (objective function) parameters.
# Note that this has no effect at all if priorPrecFactor=0
# and not for the randomly varying parameters if z$priorKappa=0.
# First find the positions of the various kinds of parameters
	rates <- startupGlobal$requestedEffects$basicRate
	objective <- ((z$set1 | z$set2 ) & !rates)
	randomInObjective <- z$set1[objective]
	fixedInObjective <- z$set2[objective]
	# (Step 29) the elements of the groupwise vector (rates of the reference
	# group, Step 28); with equal numbers of periods inRef is group == 1
	objectiveInRandom <- objective[(z$set1) & inRef]
# The two parameter vectors to be combined:
	startupTheta <- startupGlobal$theta[objective]
	priorTheta <- rep(0, sum(objective))
	priorTheta[randomInObjective] <- z$priorMu[objectiveInRandom]
# Next define the precision matrices from startupGlobal and from prior distribution
	prec <- precision(startupGlobal)
	startupPrec <- prec[objective, objective]
	priorPrec <- matrix(0, sum(objective), sum(objective))
	priorPrec[randomInObjective, randomInObjective] <-
				z$priorKappa * MASS::ginv(z$priorSigma[objectiveInRandom, objectiveInRandom])
# for the group-constant parameters, define prior mean and its precision:
	for (i in seq_along(z$set2prior))
	{
		if (z$set2prior[i])
		{
			# (Step 29) explicit position: priorPrec[fixedInObjective,
			# fixedInObjective][i,i] <- failed with one non-varying effect
			# (the 1 x 1 submatrix was dropped to a number)
			k <- which(fixedInObjective)[i]
			priorPrec[k, k] <- (1/priorSigEta[i])
			priorTheta[k] <- priorMeanEta[i] # calculated from z$priorMuEta
		}
	}
	priorPrec <- priorPrecFactor * priorPrec
# Finally the combination:
	postSigma <- MASS::ginv(startupPrec + priorPrec)
	Kelley <- postSigma %*% ((startupPrec %*% startupTheta) + (priorPrec %*% priorTheta))
	# In psychometrics the posterior mean is called the Kelley estimator

	# compute covariance matrices for random walk proposals for all groups:
	# proposalC0 for all effects;
	# proposalC0eta for eta, i.e., non-varying effects.
	# proposalCov for theta^{(1)}_j, i.e., groupwise effects.
	z$proposalCov <- list()
	precRate <- sum(diag(prec[rates,rates]))
	prec[rates,rates] <- 0
	prec[rates,objective] <- 0
	prec[objective,rates] <- 0
	diag(prec)[rates] <- precRate
	prec[objective, objective] <- (startupPrec + priorPrec)
	prec[startupGlobal$fixed,] <- 0
	prec[,startupGlobal$fixed] <- 0
	diag(prec)[startupGlobal$fixed] <- 1
	prec.PA <- prec # PA = perhaps amended
	if (inherits(try(z$proposalC0 <- chol2inv(chol(prec)),
					silent=TRUE), "try-error"))
	{
		message("precision(startupGlobal + prior) non-invertible.")
		message("This probably means the model is not identifiable.")
		message("A ridge is added to this precision matrix.")
#		stop("Non-invertible precision(startupGlobal).")
		prec.amended <- prec + 0.01*diag(nrow=dim(prec)[1])
		prec.PA <- prec.amended
		if (inherits(try(z$proposalC0 <- chol2inv(chol(prec.amended)),
					silent=TRUE), "try-error"))
		{
			message("Even the amended precision(startupGlobal + prior) is non-invertible.")
			sienaPrint(prec.amended)
			message("\n Please report this to Tom.")
			stop("Non-invertible amended precision(startupGlobal).")
		}
	}
	z$proposalC0eta <- z$proposalC0[z$set2, z$set2, drop=FALSE]
	z$forEtaVersion0 <-
		(z$set1|z$set2)&(!(rates|startupGlobal$requestedEffects$fix))
	z$proposalC0 <- z$proposalC0[z$forEtaVersion0, z$forEtaVersion0, drop=FALSE]

	startupGlobal$theta[objective] <- Kelley
	# The values to be used as starting points for the groupwise estimation
	# will be, for non-rate parameters, the Kelley estimator.

	# Now per group.	
	startup1_model <- set_model_saom(modelType = algo$modelType, 
					behModelType = algo$behModelType,
					MaxDegree=algo$MaxDegree, 
					Offset=algo$universalOffset)
	startup1_out <- set_output_saom(lessMem = TRUE)	
	if (initgainGroupwise <= 0)
	{
		startup1_algo <- set_algorithm_saom(n3=500, nsub=0, cond=FALSE,
						seed=algo$randomSeed)
	}
	else
	{
		startup1_algo <- set_algorithm_saom(n3=500, nsub=1, cond=FALSE,
						firstg=initgainGroupwise, seed=algo$randomSeed,
						maxlike=initML, localML=algo$localML)
	}
	startup1_algo$fromBayes <- TRUE
	if (initML)
	{
		startup1_algo3 <- set_algorithm_saom(n3=500, nsub=nsub, cond=FALSE,
						firstg=initgainGroupwise, seed=algo$randomSeed,
						maxlike=FALSE)  # why maxlike=FALSE?
		startup1_algo3$fromBayes <- TRUE
		startup1_algo3$ddfra <-
				diag(startupGlobal$dfra)[!effects[effects$include,"basicRate"]]/ngroups
	}

	for (i in 1:ngroups)
	{
		sienaMessage(paste("Group",i,"\n"))
		# Give the algorithm object two extra components that can be used
		# internally in siena in CalculateDerivative in phase1.r
		# to prevent a prolonged phase 1 in case of
		# non-sensitivity for certain parameters.
		if (initialEstimation != "global")
		{
			# (no siena() for the group below)
		}
		else if (sum(!effects[effects$include,"basicRate"]) >= 2)
		{
			startup1_algo$ddfra <-
				diag(startupGlobal$dfra)[!effects[effects$include,"basicRate"]]/ngroups
		}
		else
		{
			indx <- which(!effects[effects$include,"basicRate"]) # has length 1
			startup1_algo$ddfra <- startupGlobal$dfra[indx,indx]/ngroups
		}
		flush.console()
	# roughly estimate varying parameters
		nActors[i] <- length(data[[i]]$nodeSets[[1]])
		# "use" will indicate the coordinates of the global parameters
		# used for this group,
		# and "rates" indicates the rate parameters among these.
		use <- rep(TRUE, startupGlobal$pp)
		rates <- startupGlobal$requestedEffects$basicRate
		use[rates] <- FALSE
		use[startupGlobal$requestedEffects$group==i] <- TRUE
		rates <- rates[use]
		# project model specification to the single group:
		oPS <- attr(effects, "onePeriodSde")
		if (is.null(oPS)){oPS <- FALSE}
		if (ngroups <= 1)
		{
			effects0 <- effects
			startup1 <- startupGlobal
		}
		else
		{
			effects0 <- make_specification(data[[i]],
						nintn=numberIntn(effects), behNintn=numberBehIntn(effects),
						onePeriodSde=oPS)
			# The following function copies the model specification,
			# except for the basic rate effects for other groups,
			# copies estimated values in startupGlobal to initial values in effects0,
			# and fixes non-random effects.
			effects0 <- projectEffects(effects0,effects,startupGlobal,i)
		}
		if ((ngroups >= 2) && (initialEstimation != "global"))
		{
			# the groupwise estimates (bayesStartGroups) for the varying
			# parameters, the global values (means of the groups) for the
			# others
			startup1 <- bayesGroupStart(startupGlobal, i, use,
				!effects0$fix[effects0$include])
			startup1$requestedEffects <- effects0[effects0$include, ]
		}
		else if (ngroups >= 2)
		{
			sienaMessage("Estimate initial parameters group", i, "\n")
			# nbrNodes as in the global estimation above; without it this
			# groupwise step (phase 3 with n3=500 for every group) runs
			# single-threaded and dominates the initialization time
			startup1 <- siena(data=data[[i]], effects=effects0,
							control_model=startup1_model,
							control_algo=startup1_algo,
							control_out=startup1_out,
							thetaBound=Inf, batch=TRUE, silent=silentstart,
							nbrNodes=nbrNodes, clusterType=clusterType)
			if (initML)
			{	# hybrid procedure: phase1 ML, phase3 MoM.
			startup1 <- siena(data=data[[i]], effects=effects0,
						control_model=startup1_model,
						control_algo=startup1_algo3,
						control_out=startup1_out,
						thetaBound=Inf, batch=TRUE, silent=silentstart,
						nbrNodes=nbrNodes, clusterType=clusterType,
						prevAns=startup1)
			}
			sienaMessage("\nInitial estimate obtained\n",
				noquote(sprintf("%5.3f",startup1$theta)),"\n")
		}
		initialEstimates[i,use] <- startup1$theta
		factorsBasicRate[i,use] <- (1/nActors[i])*startup1$theta
		# non-rate parameters will be dropped from this object, hence the name
		rateParameters[match(rateKeys[reqEff$basicRate & (reqEff$group == i)],
			refRateKeys), i] <- trafo(startup1$theta[rates])
		# estimate uncertainties for this group:

		precGroup <- w*precision(startup1) +
			((1-w)/ngroups)*prec.PA[use,use,drop=FALSE]
		covmati <- tryCatch(chol2inv(chol(precGroup)),
			error = function(e)
			{
				# (possible without siena() for this group: parameters
				# without an estimate in the group)
				chol2inv(chol(precGroup + 0.01*diag(nrow(precGroup))))
			})
		# now covmati is the roughly estimated covariance matrix
		# of the parameter estimate for group i.
		# Transform this to the trafo scale for the rate parameters:
		# double t() in view of recycling rule for matrix arithmetic
		covmati[,rates] <- t(t(covmati[,rates])*devtrafo(startup1$theta[rates]))
		covmati[rates,] <- covmati[rates,]*devtrafo(startup1$theta[rates])
		covmati[rates,!rates] <- 0
		covmati[!rates,rates] <- 0
		# truncate in case rate parameters have a too large variance
		largeRates <- rates & (diag(covmati) > rateVarScale)
		if (any(largeRates))
		{
			rfactor <- sqrt(rateVarScale/(diag(covmati)[largeRates]))
		# double t() in view of recycling rule for matrix arithmetic
			covmati[,largeRates] <- t(t(covmati[,largeRates])*rfactor)
			covmati[largeRates,] <- covmati[largeRates,]*rfactor
		}
		# For the proposal, we do not need the fixed effects
		# (which now includes the non-varying effects)
		z$proposalCov[[i]] <- covmati[
				!effects0$fix[effects0$include], !effects0$fix[effects0$include]]
		if (i == refGroup)
		{
			effects0Ref <- effects0
		}
# Another idea would be to also take the prior into account
# and use the quasi-posterior. Not pursued now.
	} # end for (i in 1:ngroups)

	# (the effects of the reference group, which has all periods)
	z$effectName <- effects0Ref$effectName[effects0Ref$include]
	z$effectDepvar <- effects0Ref$name[effects0Ref$include]
	z$requestedEffects <- startup1$requestedEffects
	z$FRAN <- getFromNamespace(algo$FRANname, pkgname)
	# multi_siena has no thetaBound: divergent estimates are checked above
	# and below (non-rate parameters > 40). With the default 50, large
	# initial rates of small groups stopped with "thetaBound in the call
	# of siena07 should be set higher."
	z$thetaBound <- Inf
	z <- initializeFRAN(z, algo, data=data, effects=effects,
				prevAns=prevAns, initC=FALSE)
	if (!inherits(z$initialResults, "sienaFit"))
	{
		# (for siena.table) the numbers of observations, as in the f of a fit
		z$initialResults$f <- structure(list(),
			observations=attr(z$f, "observations"))
	}
	z$initialEstimation <- initialEstimation
	z$thetaMat <- initialEstimates
	z$basicRate <- z$requestedEffects$basicRate
	z$fix <- z$requestedEffects$fix
	z$nGroup <- z$f$nGroup

	if (max(abs(initialEstimates[,(!z$basicRate)&(!z$fix)]), na.rm=TRUE) > 40)
	{
		sienaMessage("\nThe initial estimates are\n")
		sienaPrint(initialEstimates)
		message("\nThe largest absolute value is ",
				max(abs(initialEstimates), na.rm=TRUE),
				"\nwhich is too large for good operation of this function.\n",
				"\nAdvice: use a smaller value of initgainGroupwise (perhaps 0).\n")
		save(startupGlobal, initialEstimates, file="startupGlobal.RData")
		message("startupGlobal and initialEstimates saved.")
		stop("Divergent initial estimate.")
	}

	# Further down the initial parameter values for the rate parameters are
	# truncated depending on the prior for the rates.
	# This might also be done for other parameters. Not done now.

	groupPeriods <- attr(z$f, "groupPeriods")
	netnames <- z$f$depNames
	# Prepare some objects used for bookkeeping:
	# ? Can't the data parameter be omitted in the following:
	z$rateParameterPosition <-
		lapply(1:z$nGroup, function(i, periods, data)
		   {
			   lapply(1:periods[i], function(j)
				  {
					  rateEffects <-
						  z$requestedEffects[z$requestedEffects$basicRate &
									z$requestedEffects$period == j &
									z$requestedEffects$group == i,]
					  rateEffects <-
						  rateEffects[match(netnames,
											rateEffects$name), ]
					  tmp <- as.numeric(row.names(rateEffects))
					  names(tmp) <- netnames
					  tmp
				  }
					  )
		   }, periods=groupPeriods - 1, data=z$f[1:z$nGroup]
			   )
	z$ratePositions <- lapply(z$rateParameterPosition, unlist)
	# (Step 28) the reference group (most periods) and the elements of the
	# parameter vectors of the groups (see bayesGroupSlots)
	z$refGroup <- refGroup
	refCols <- sort(c(z$ratePositions[[refGroup]],
		which(!z$requestedEffects$basicRate)))
	keysAll <- paste(z$requestedEffects$name, z$requestedEffects$period)
	z$groupSlots <- lapply(1:z$nGroup, function(i)
		{
			slots <- refCols
			isRate <- z$requestedEffects$basicRate[refCols]
			own <- z$ratePositions[[i]]
			slots[isRate] <- own[match(keysAll[refCols[isRate]], keysAll[own])]
			slots
		})
	z$anyLatent <- anyNA(unlist(z$groupSlots))
	# Indicator of parameters in the parameter vector of length pp,
	# for which the hierarchical model applies,
	# which is the set of all parameters without the basic rate parameters:
#	z$generalParameters <- (z$requestedEffects$group == 1) & (!z$basicRate)
	# Dependent variable:
#	z$dependentVariable <- z$requestedEffects$name

	# Number of parameters in each group:
	z$TruNumPars <- sum( !z$basicRate ) + length(z$ratePositions[[refGroup]])
	z$TruNumParsPlus <- z$TruNumPars
	if (priorRatesFromData < 0)
	{
		z$TruNumPars <- sum(!z$basicRate )
	}
	scf <- (2.38^2)/z$TruNumPars
# theoretically optimal value according to Roberts & Rosenthal, 2001;
# also see earlier occurrence of 2.38.
	z$scaleFactors <- rep(scf, z$nGroup)
	if (z$p2 > 0)
	{
		z$scaleFactorEta <- (2.38^2)/z$p2
	}
	else
	{
		z$scaleFactorEta <- 1
	}
	z$scaleFactor0 <- z$scaleFactorEta

	# Construction of indicator of parameters of the hierarchical model
	# within the groupwise parameters:
	# Question: Why does this use effects, and not requestedEffects?
	# Answer: because effects is the argument of the function initializeBayes.

	vec1 <- 4 - effects$randomEffects[effects$include]
	vec1[effects$fix[effects$include]] <- 5
	vec1[z$basicRate] <- 2
	vec1[z$ratePositions[[refGroup]]] <- 1
	# now 1=rates group 1 (Step 28: of the reference group); 2=other rates; 3=randomly varying;
	# 4 = estimated non-varying (eta); 5 = rate & (non-estimated, i.e. fixed).
	# set1 = (1,2,3) set2 = (4)
	# Note that fixed rates still have code 1 or 2.
	z$generalParametersInGroup <- vec1[vec1!= 2] %in% c(3,4,5)
	z$varyingGeneralParametersInGroup <- vec1[vec1!= 2] == 3
	z$varyingParametersInGroup <- vec1[vec1!= 2] %in% c(1,3)
	z$varyingEstimatedParametersInGroup <- vec1[(vec1!= 2) & (vec1!= 5) ] %in% c(1,3)
    z$estimatedNonvaryingParametersInGroup <- vec1[vec1!= 2] == 4
	z$varyingInEstimatedOrFixed <- vec1[vec1 %in% c(1,3,4,5)] %in% c(1,3)

	if (incidentalBasicRates)
	{
		z$randomParametersInGroup <- vec1[vec1!= 2] == 3
	}
	else
	{
		z$randomParametersInGroup <- z$varyingParametersInGroup
	}
	z$varyingNonRateInEstimated <- vec1[vec1 %in% c(1,3,4)] == 3
	z$varyingInEstimated <- vec1[vec1 %in% c(1,3,4)] %in% c(1,3)
	z$objectiveInVarying <- vec1[vec1 %in% c(1,3)] == 3
	z$ratesInVarying <- !z$objectiveInVarying
	z$varyingObjectiveParameters <- vec1 == 3
	# Default prior mean 2 for the basic rates (as documented for
	# priorRatesFromData = 0 and priorMu = NULL; for 1 and 2 it is replaced
	# below). This was done before z$ratesInVarying existed, so that the
	# prior mean of the rates was 0.
	if (is.null(priorMu) && (priorRatesFromData >= 0) && !incidentalBasicRates)
	{
		z$priorMu[z$ratesInVarying] <- 2
	}

# Further determination of priors
	z$priorDf <- z$p1 + 2
	if (!is.null(priorDf))
	{
		if (priorDf > 0)
		{
			z$priorDf <- priorDf
		}
	}
	if (z$priorDf + z$nGroup <= z$p1)
	{
		z$priorDf <- z$p1 - z$nGroup + 2
	}
	if (oneGroup && (priorRatesFromData > 0))
	{
		# One group: no rates of other groups to base the prior on. The prior
		# of the rates is centered at the initial estimates, with variance 4
		# times their squared standard errors (a weak prior on the right
		# scale), independent of each other and of the other parameters.
		refRates <- reqEff$basicRate & (reqEff$group == refGroup)
		rateSE <- sqrt(diag(startupGlobal$covtheta))[refRates] *
			devtrafo(startupGlobal$theta[refRates])
		bad <- !is.finite(rateSE) | (rateSE <= 0)
		rateSE[bad] <- rateParameters[bad, 1] / 2
		z$priorMu[z$ratesInVarying] <- rateParameters[, 1]
		z$priorSigma[z$ratesInVarying,] <- 0
		z$priorSigma[,z$ratesInVarying] <- 0
		diag(z$priorSigma)[z$ratesInVarying] <- 4 * rateSE^2
	}
	else
	{
	if ((priorRatesFromData == 2) && anyNA(rateParameters))
	{
		# (Step 28) the robust estimates need all groups to have all periods
		warning('priorRatesFromData = 2 needs equal numbers of periods; changed to 1.',
				noBreaks. = TRUE)
		priorRatesFromData <- 1
	}
	if (priorRatesFromData == 2)
	{
	# Rate parameters are nuisance parameters, and get a data-induced prior;
	# robust estimates for location and scale plus a small ridge.
		## require(MASS)
		if (ncol(rateParameters) <= nrow(rateParameters))
		{
			try.error <- (inherits(try(
						robustRates <- cov.trob(t(rateParameters)),
								silent=TRUE), "try-error"))
		}
		else
		{
			try.error <- (inherits(try(
					robustRates <- cov.mcd(t(rateParameters), nsamp="sample"),
								silent=TRUE), "try-error"))
		}
		if (try.error)
		{
			warning('Condition priorRatesFromData=2 impossible, changed to 1.',
								noBreaks. = TRUE)
			priorRatesFromData <- 1
		}
		else
		{
			z$priorMu[z$ratesInVarying] <- robustRates$center
			z$priorSigma[z$ratesInVarying,] <- 0
			z$priorSigma[,z$ratesInVarying] <- 0
			z$priorSigma[z$ratesInVarying,z$ratesInVarying] <-
				reductionFactor * robustRates$cov
			diag(z$priorSigma)[z$ratesInVarying] <-
				(diag(z$priorSigma)[z$ratesInVarying] + 0.01)
		}
	}
	if (priorRatesFromData == 1)
	{
	# Rate parameters are nuisance parameters, and get a data-induced prior;
	# observed covariance matrix plus a small ridge.
		if (anyNA(rateParameters))
		{
			# (Step 28) groups with fewer periods: means and covariances over
			# the groups that have the periods; a covariance that cannot be
			# computed is 0, a variance the mean of the others
			z$priorMu[z$ratesInVarying] <- rowMeans(rateParameters, na.rm=TRUE)
			rateCov <- suppressWarnings(cov(t(rateParameters),
				use="pairwise.complete.obs"))
			dv <- diag(rateCov)
			dv[is.na(dv)] <- mean(dv, na.rm=TRUE)
			rateCov[is.na(rateCov)] <- 0
			diag(rateCov) <- dv
		}
		else
		{
			z$priorMu[z$ratesInVarying] <- rowMeans(rateParameters)
			rateCov <- cov(t(rateParameters))
		}
		z$priorSigma[z$ratesInVarying,] <- 0
		z$priorSigma[,z$ratesInVarying] <- 0
		z$priorSigma[z$ratesInVarying,z$ratesInVarying] <-
			reductionFactor * rateCov
		diag(z$priorSigma)[z$ratesInVarying] <-
			(diag(z$priorSigma)[z$ratesInVarying] + 0.01)
	}
	} # end else (oneGroup)
	# Truncate initial parameter values for the rate parameters
	# depending on the prior for the rates:
	if ((priorRatesFromData >= 0) & (!incidentalBasicRates)) # else all rates are fixed or incidental
	{
	rateBound <- z$priorMu[z$ratesInVarying] +
		2*sqrt(diag(z$priorSigma)[z$ratesInVarying])
	# (Steps 28, 29: potential bug 19 fixed) each rate with the bound of its
	# own dependent variable and period. Before, the bounds were recycled
	# over thetaMat[, basicRate] (all groups) and then paired with
	# ratePositions, which is ordered by period, not by dependent variable.
	rateSlots <- which(!z$generalParametersInGroup)
	for (group in 1:z$nGroup)
	{
		m <- bayesRateMap(z, group)
		z$thetaMat[group, m$cols] <- pmin(z$thetaMat[group, m$cols],
			rateBound[match(m$slots, rateSlots)])
	}
	}

	z$incidentalBasicRates <- incidentalBasicRates
	z$priorRatesFromData <- priorRatesFromData
	z$delta <- delta
	z$gamma <- gamma
	z$reductionFactor <- reductionFactor
	## (The minimum of nmain and nwarm is checked in checkWarmMain().)

	z$nwarm <- nwarm
	z$nprewarm <- nprewarm
	z$nmain <- nmain
	z$priorRatesFromData <- priorRatesFromData
	z$Kelley <- Kelley
	z$postSigma <- postSigma

	# Now generalParametersInGroup is a logical vector of length TruNumPars,
	# indicating the non-basicRate parameters.

	if (sum(z$basicRate) != length(unlist(z$ratePositions)))
		{
		stop("Function multi_siena does not allow non-basic rate parameters.")
		}
	# thetaMat must get some NAs so that in sampleVaryingParameters it will be
	# clear which values are meaningless and will not be operated upon.
	# These have to always stay NA.
	for (i in 1:z$nGroup)
	{
		use <- rep(FALSE, z$pp)
		use[z$ratePositions[[i]]] <- TRUE
		use[!z$basicRate] <- TRUE
		z$thetaMat[i, !use] <- NA
		factorsBasicRate[i, !use] <- NA
	}
	z$factorsBasicRate <- factorsBasicRate[,z$basicRate]
	z$factorsEta <- diag(postSigma)[fixedInObjective]


#cat("factorsBasicRate\n", z$factorsBasicRate,"\n")
#cat("factorsEta\n", z$factorsEta,"\n")
	# (Step 28) latent rates for the periods a group does not have: start at
	# the mean over the groups that have them
	z$latent <- NULL
	if (z$anyLatent)
	{
		obs <- bayesGroupParameters(z)
		z$latent <- matrix(NA_real_, z$nGroup, ncol(obs))
		for (i in 1:z$nGroup)
		{
			miss <- is.na(z$groupSlots[[i]])
			z$latent[i, miss] <- colMeans(obs[, miss, drop=FALSE], na.rm=TRUE)
		}
	}
	# Potential bug 18 fixed (Step 28): the parameter vectors of the groups
	# (bayesGroupParameters), not matrix(thetaMat[!is.na(thetaMat)], nGroup,
	# ...), which mixed the rates of groups and periods for groups with two
	# or more periods. Identical for one period per group.
	meanThetaMat <- colMeans(bayesGroupParameters(z))
	if (priorRatesFromData < 0)
	{
		z$muTemp <- matrix(meanThetaMat[z$varyingGeneralParametersInGroup], z$p1, 1)
	}
	else
	{
		z$muTemp <- matrix(meanThetaMat[z$randomParametersInGroup], z$p1, 1)
	}
	z$SigmaTemp <- diag(z$p1)
	if ((initialEstimation == "groups") && (z$nGroup >= 2) && (z$p1 > 0))
	{
		# the covariance matrix between the groups of the groupwise
		# estimates (plus a ridge), as mu is their mean
		sel <- if (priorRatesFromData < 0) z$varyingGeneralParametersInGroup else
			z$randomParametersInGroup
		groupCov <- cov(bayesGroupParameters(z)[, sel, drop=FALSE])
		diag(groupCov) <- diag(groupCov) + 0.01
		if (!anyNA(groupCov))
		{
			z$SigmaTemp <- groupCov
		}
	}
	z$oneGroup <- oneGroup
	if (oneGroup)
	{
		# the prior of the parameters of the group; mu and Sigma are not
		# sampled (sampleMuSigma is for two or more groups)
		z$muTemp <- z$priorMu
		z$SigmaTemp <- z$priorSigma
	}

	is.batch(TRUE)

	# nbrNodes >= 2: the groups and periods of the MCMC steps run in
	# nbrNodes threads (bayesChainSteps, bayesLoglik); earlier a PSOCK
	# cluster was started here, which failed in getProbabilitiesFromC.
	z$cl <- NULL
	z$bayesThreads <- if (nbrNodes > 1) as.integer(nbrNodes) else NULL
	## z$returnDataFrame <- TRUE # chains come back as data frames not lists
	z$returnChains <- FALSE
	z$startingDate <- date()
	z
} # end initializeBayes

##@bayesStartGroups used in initializeBayes: starting values without
## siena() for all groups together. initialEstimation "groups": siena() for
## each group separately (or the results in prevAnsList); the non-varying
## parameters start at the mean over the groups, the varying ones of each
## group at its own estimate (bayesGroupStart), mu at the mean and Sigma at
## the covariance matrix between the groups. Group-level effects (of a
## covariate that is constant within each group; their change statistics
## are proportional to those of the density or linear shape effect) cannot
## be estimated within a group: they are fixed at 0 there, and start at the
## coefficient of the regression of the groups' density (linear shape)
## estimates on the value of the effect relative to the density (for a
## dummy variable: the difference in the mean density); the density
## estimates of the groups are corrected for these. initialEstimation
## "none": the initial values of the effects object, and proposal standard
## deviations of 0.1 (for the rates 0.1 times the rate), adapted during the
## warming phase.
## Returns a list that takes the place of the global siena() result.
bayesStartGroups <- function(data, effects, algo, initialEstimation,
	prevAnsList=NULL, initgainGlobal=0.1, nbrNodes=1, silentstart=TRUE,
	clusterType="PSOCK")
{
	ngroups <- length(data)
	reqEff <- effects[effects$include, ]
	pp <- nrow(reqEff)
	rates <- reqEff$basicRate
	objective <- !rates
	theta0 <- reqEff$initialValue
	surrogate0 <- list(requestedEffects=reqEff, theta=theta0)
	oPS <- attr(effects, "onePeriodSde")
	if (is.null(oPS)) {oPS <- FALSE}
	startup_model <- set_model_saom(modelType = algo$modelType,
		behModelType = algo$behModelType, MaxDegree=algo$MaxDegree,
		Offset=algo$universalOffset)
	startup_algo <- set_algorithm_saom(n3=500,
		nsub=if (initgainGlobal <= 0) 0 else 2, cond=FALSE,
		firstg=initgainGlobal, seed=algo$randomSeed)
	startup_out <- set_output_saom(lessMem = TRUE)
	# estimates by group and global position (NA: not estimated)
	thetaG <- matrix(NA_real_, ngroups, pp)
	seG <- matrix(NA_real_, ngroups, pp)
	shiftG <- matrix(NA_real_, ngroups, pp)
	groupPrec <- vector("list", ngroups)
	uses <- vector("list", ngroups)
	if (initialEstimation == "groups")
	{
		sienaMessage("Estimate initial parameters for each group separately\n")
	}
	for (i in 1:ngroups)
	{
		use <- objective | (reqEff$group == i)
		uses[[i]] <- use
		effs <- make_specification(data[[i]], nintn=numberIntn(effects),
			behNintn=numberBehIntn(effects), onePeriodSde=oPS)
		effs <- projectEffects(effs, effects, surrogate0, i)
		incl <- which(effs$include)
		if (length(incl) != sum(use))
		{
			stop("The model specification for group ", i, " could not be ",
				"made from effects (", length(incl), " instead of ", sum(use),
				" effects); use initialEstimation = \"global\".")
		}
		# all parameters that are estimated in the model (projectEffects
		# fixed the non-varying ones)
		nonRate <- incl[!effs$basicRate[incl]]
		effs$fix[nonRate] <- reqEff$fix[objective]
		if (initialEstimation == "none")
		{
			thetaG[i, use] <- theta0[use]
			groupPrec[[i]] <- defaultBayesPrecision(theta0[use], rates[use])
			next
		}
		sh <- groupLevelShifts(data[[i]], effs)
		shiftG[i, use] <- sh
		if (is.null(prevAnsList))
		{
			# group-level effects cannot be estimated within the group
			glev <- !is.na(sh) & !effs$fix[incl]
			if (any(glev))
			{
				effs$fix[incl[glev]] <- TRUE
				effs$initialValue[incl[glev]] <- 0
			}
			sienaMessage("Group", i, "\n")
			fit <- siena(data=data[[i]], effects=effs,
				control_model=startup_model, control_algo=startup_algo,
				control_out=startup_out, thetaBound=Inf, batch=TRUE,
				silent=silentstart, nbrNodes=nbrNodes, clusterType=clusterType)
		}
		else
		{
			fit <- prevAnsList[[i]]
		}
		al <- alignGroupFit(fit, effs[incl, ])
		large <- objective[use] & !is.na(al$theta) & (abs(al$theta) > 40)
		if (any(large))
		{
			message("Group ", i, ": the estimates of ",
				paste(effs$effectName[incl][large], collapse=", "),
				" are larger than 40 and are not used.")
			al$theta[large] <- NA
			al$se[large] <- NA
			al$prec[large, ] <- 0
			al$prec[, large] <- 0
		}
		thetaG[i, use] <- al$theta
		seG[i, use] <- al$se
		groupPrec[[i]] <- al$prec
	}
	theta <- theta0
	glevCoef <- rep(NA_real_, pp)
	glevSE <- rep(NA_real_, pp)
	groupEstimates <- NULL
	if (initialEstimation == "groups")
	{
		# the groupwise estimates as they are (before the correction for
		# the group-level effects below)
		groupEstimates <- bayesGroupEstimatesTable(data, reqEff, thetaG, seG)
		# group-level effects: estimated in no group, group-level in all
		glevel <- objective & apply(is.na(thetaG), 2, all) &
			apply(!is.na(shiftG), 2, all)
		for (v in unique(reqEff$name[glevel]))
		{
			base <- which(objective & (reqEff$name == v) & (reqEff$type == "eval") &
				(reqEff$shortName %in% c("density", "linear")))
			ks <- which(glevel & (reqEff$name == v))
			if (length(base) != 1)
			{
				next
			}
			y <- thetaG[, base]
			ok <- !is.na(y)
			X <- cbind(1, shiftG[ok, ks, drop=FALSE])
			if (sum(ok) < 2)
			{
				next
			}
			reg <- stats::lm.fit(X, y[ok])
			b <- reg$coefficients[-1]
			b[is.na(b)] <- 0
			glevCoef[ks] <- b
			dfres <- sum(ok) - reg$rank
			if (dfres > 0)
			{
				s2 <- sum(reg$residuals^2) / dfres
				V <- tryCatch(s2 * chol2inv(chol(crossprod(X))),
					error = function(e) NULL)
				if (!is.null(V))
				{
					glevSE[ks] <- sqrt(diag(V)[-1])
				}
			}
			# the density (linear shape) of the groups without the
			# group-level effects
			thetaG[, base] <- thetaG[, base] -
				drop(shiftG[, ks, drop=FALSE] %*% b)
			sienaMessage("Starting values of group-level effects for ", v,
				" from the regression of the groups' ", reqEff$shortName[base],
				" estimates:\n")
			sienaPrint(stats::setNames(round(b, 4), reqEff$effectName[ks]))
		}
		# the global values: the rates of each group, the means of the groups
		for (k in which(objective))
		{
			if (any(!is.na(thetaG[, k])))
			{
				theta[k] <- mean(thetaG[, k], na.rm=TRUE)
			}
			else if (!is.na(glevCoef[k]))
			{
				theta[k] <- glevCoef[k]
			}
		}
		for (k in which(rates))
		{
			g <- reqEff$group[k]
			if (!is.na(thetaG[g, k]))
			{
				theta[k] <- thetaG[g, k]
			}
		}
	}
	# the precision of the global estimate: the sum of those of the groups
	prec <- matrix(0, pp, pp)
	for (i in 1:ngroups)
	{
		prec[uses[[i]], uses[[i]]] <- prec[uses[[i]], uses[[i]]] + groupPrec[[i]]
	}
	noPrec <- !(diag(prec) > 0)
	noPrec[is.na(noPrec)] <- TRUE
	if (any(noPrec))
	{
		pr <- ifelse(is.na(glevSE) | !(glevSE > 0), 1, 1/glevSE^2)
		prec[noPrec, ] <- 0
		prec[, noPrec] <- 0
		diag(prec)[noPrec] <- pr[noPrec]
	}
	groupTheta <- lapply(1:ngroups, function(i) thetaG[i, uses[[i]]])
	if (any(!is.na(glevCoef)))
	{
		groupEstimates$groupLevel <- stats::setNames(glevCoef[!is.na(glevCoef)],
			paste0(reqEff$name, ": ", reqEff$effectName)[!is.na(glevCoef)])
	}
	reqEff$initialValue <- theta
	list(requestedEffects=reqEff, theta=theta, pp=pp, fixed=reqEff$fix,
		prec=prec, covtheta=MASS::ginv(prec), groupTheta=groupTheta,
		groupPrec=groupPrec, groupEstimates=groupEstimates,
		thetaFromFile=FALSE, initialEstimation=initialEstimation)
}

##@defaultBayesPrecision used in bayesStartGroups: precision for proposal
## standard deviations 0.1 for the non-rate parameters and 0.1 times the
## rate for the rates (0.1 for the log rates)
defaultBayesPrecision <- function(theta, isRate)
{
	sds <- ifelse(isRate, 0.1 * pmax(abs(theta), 0.1), 0.1)
	diag(1/sds^2, nrow=length(theta))
}

##@groupLevelShifts used in bayesStartGroups: for the included effects of
## effs (one group), the ratio of the change statistics to those of the
## density (network) or linear shape (behavior) effect of the same dependent
## variable if this ratio is the same for all changes and periods (a
## group-level effect, not identified within the group), else NA.
groupLevelShifts <- function(dat, effs)
{
	inc <- effs[effs$include, ]
	shifts <- rep(NA_real_, nrow(inc))
	cc <- tryCatch(getChangeContributions(dat, effs), error=function(e) NULL)
	if (is.null(cc))
	{
		return(shifts)
	}
	depNames <- names(dat$depvars)
	isContrib <- (inc$type == "eval") &
		(inc$netType %in% c("oneMode", "bipartite", "behavior"))
	rowsOrd <- unlist(lapply(depNames, function(v) which(isContrib & (inc$name == v))))
	if (length(rowsOrd) != length(cc[[1]][[1]]))
	{
		return(shifts)
	}
	values <- lapply(seq_along(rowsOrd), function(e)
		unlist(lapply(cc[[1]], function(per) unlist(per[[e]]))))
	for (v in depNames)
	{
		mine <- which(inc$name[rowsOrd] == v)
		base <- mine[inc$shortName[rowsOrd[mine]] %in% c("density", "linear")]
		if (length(base) != 1)
		{
			next
		}
		xb <- values[[base]]
		for (e in setdiff(mine, base))
		{
			xk <- values[[e]]
			ok <- is.finite(xb) & is.finite(xk)
			nz <- ok & (xb != 0)
			if (!any(nz) || any(xk[ok & (xb == 0)] != 0))
			{
				next
			}
			r <- xk[nz] / xb[nz]
			if (max(abs(r - r[1])) <= 1e-8 * max(1, abs(r[1])))
			{
				shifts[rowsOrd[e]] <- r[1]
			}
		}
	}
	shifts
}

##@alignGroupFit used in bayesStartGroups: estimates, standard errors and
## precision matrix of a siena() result for one group, for the effects of
## target (the included effects of the group's specification); NA (0 in the
## precision matrix) for effects that are not estimated in fit.
alignGroupFit <- function(fit, target)
{
	keyOf <- function(e) make.unique(paste(e$name, e$shortName, e$type,
		e$interaction1, e$interaction2,
		ifelse(e$basicRate, e$period, ""), sep="|"))
	fe <- fit$requestedEffects
	m <- match(keyOf(target), keyOf(fe))
	n <- nrow(target)
	ok <- !is.na(m)
	ok[ok] <- !fe$fix[m[ok]]
	theta <- rep(NA_real_, n)
	se <- rep(NA_real_, n)
	prec <- matrix(0, n, n)
	theta[ok] <- fit$theta[m[ok]]
	if (!is.null(fit$covtheta) && any(ok))
	{
		cv <- as.matrix(fit$covtheta)[m[ok], m[ok], drop=FALSE]
		se[ok] <- sqrt(pmax(diag(cv), 0))
		if (all(is.finite(cv)))
		{
			prec[ok, ok] <- MASS::ginv(cv)
		}
	}
	list(theta=theta, se=se, prec=prec)
}

##@bayesGroupEstimatesTable used in bayesStartGroups: the groupwise
## estimates and standard errors (groups by parameters: the rates by
## dependent variable and period, then the other effects), and a message
## with their means and standard deviations between the groups
bayesGroupEstimatesTable <- function(data, reqEff, thetaG, seG)
{
	rates <- reqEff$basicRate
	rateKeys <- paste(reqEff$name, reqEff$period)
	keys <- unique(rateKeys[rates])
	ngroups <- nrow(thetaG)
	theta <- matrix(NA_real_, ngroups, length(keys))
	se <- theta
	for (i in 1:ngroups)
	{
		mine <- which(rates & (reqEff$group == i))
		theta[i, match(rateKeys[mine], keys)] <- thetaG[i, mine]
		se[i, match(rateKeys[mine], keys)] <- seG[i, mine]
	}
	rateNames <- vapply(keys, function(k)
		{
			r <- which(rates & (rateKeys == k))[1]
			paste0(reqEff$name[r], ": rate period ", reqEff$period[r])
		}, "", USE.NAMES=FALSE)
	objNames <- paste0(reqEff$name[!rates], ": ", reqEff$effectName[!rates])
	theta <- cbind(theta, thetaG[, !rates, drop=FALSE])
	se <- cbind(se, seG[, !rates, drop=FALSE])
	groupNames <- names(data)
	if (is.null(groupNames))
	{
		groupNames <- paste("group", 1:ngroups)
	}
	dimnames(theta) <- list(groupNames, c(rateNames, objNames))
	dimnames(se) <- dimnames(theta)
	n <- colSums(!is.na(theta))
	means <- colMeans(theta, na.rm=TRUE)
	sds <- apply(theta, 2, function(x) if (sum(!is.na(x)) >= 2)
		stats::sd(x, na.rm=TRUE) else NA_real_)
	means[n == 0] <- NA
	summ <- data.frame(mean=round(means, 3), sd=round(sds, 3), groups=n,
		row.names=colnames(theta))
	sienaMessage("\nGroupwise estimates: mean and standard deviation",
		"between the groups\n")
	sienaPrint(summ)
	list(theta=theta, se=se, summary=summ)
}

##@bayesGroupStart used in initializeBayes: the starting values of group i
## (positions use of the global parameters): the groupwise estimates for
## the varying parameters, the global values for the others
bayesGroupStart <- function(startupGlobal, i, use, varying)
{
	th <- startupGlobal$theta[use]
	own <- startupGlobal$groupTheta[[i]]
	sel <- varying & !is.na(own)
	th[sel] <- own[sel]
	list(theta=th, prec=startupGlobal$groupPrec[[i]])
}

##@projectEffects used in initializeBayes to project model specification
# modified version of update_theta
# model specification of prevAnss is transferred to effs for group ii
# and !randomEffects are fixed.
# Since interactions are defined by referring for the interacting effects
# to numbers in the effects object,
# and the within-group effects object has a different numbering
# than the multi-group effects object,
# the main effects are treated in a more easy way,
# and the interaction effects are treated specially.
projectEffects <- function(effs, theEffects, prevAnss, ii)
{
	# take out from effs the default effects in the objective function.
	# these will be added later on if they are included in prevAnss$effects
	# (which normally will be the case, but not always).
	effs[effs$shortName=='density','include'] <- FALSE
	effs[effs$shortName=='recip','include'] <- FALSE
	effs[effs$shortName=='linear','include'] <- FALSE
	effs[effs$shortName=='quad','include'] <- FALSE

	prevReqEffects <- prevAnss$requestedEffects
# this is the list of requested effects;
# if any interactions are included in prevEffects without some
# corresponding main effects then prevEffects contains, in addition,
# those main effects .
	prevReqEffects$initialValue <- prevAnss$theta
# this is the same as prevReqEffects <- update_theta(prevEffects, prevAnss)
# but without also including the interactions:
# since interacting effects have identifying numbers (effects1, effects2, effects3)
# that differ between prefReqEffects and effs,
# they must be treated separately.
	oldInteract <- (prevReqEffects$shortName %in% c("unspInt" , "behUnspInt"))
	oldlist <- apply(prevReqEffects[(!oldInteract),], 1, function(x)
					paste(x[c("name", "shortName",
							"type",
							"interaction1", "interaction2",
							"period")],
						collapse="|"))
	efflist <- apply(effs, 1, function(x)
					paste(x[c("name", "shortName",
							"type",
							"interaction1", "interaction2",
							"period")],
						collapse="|"))
	use <- efflist %in% oldlist
	# first define the include column for the main effects
	effs$include[use] <-
		prevReqEffects$include[!oldInteract][match(efflist, oldlist)][use]
	# (oldlist has the rows !oldInteract: match() numbers those)
	# this is all TRUE;
	# these are only for the main effects (!oldInteract);
	# now treat the include column for the interactions
	if (sum(oldInteract) >= 1)
	{
		# get the characteristics of the interactions
		Names <- prevReqEffects$name[oldInteract]
		Types <- prevReqEffects$type[oldInteract]
		effects1 <- prevReqEffects$effect1[oldInteract]
		effects2 <- prevReqEffects$effect2[oldInteract]
		effects3 <- prevReqEffects$effect3[oldInteract]
		# look up the interacting main effects
		# Note that some of effects3 may be 0,
		# and theEffects[0,] does not exist.
		shortNames1 <- theEffects[effects1,'shortName']
		shortNames2 <- theEffects[effects2,'shortName']
		shortNames3 <- rep('', length(effects3))
		shortNames3[(effects3 > 0)] <-
						theEffects[effects3[(effects3 > 0)],'shortName']
		interactions11 <- theEffects[effects1,'interaction1']
		interactions12 <- theEffects[effects2,'interaction1']
		interactions13 <- rep('', length(effects3))
		interactions13[(effects3 > 0)] <-
						theEffects[effects3[(effects3 > 0)],'interaction1']
		interactions21 <- theEffects[effects1,'interaction2']
		interactions22 <- theEffects[effects2,'interaction2']
		interactions23 <- rep('', length(effects3))
		interactions23[(effects3 > 0)] <-
						theEffects[effects3[(effects3 > 0)],'interaction2']
		# put the interactions in the groupwise effects object
		for (i in seq_along(effects1))
		{
			if (effects3[i] == 0)
			{
				effs <- includeInteraction(effs,
					shortNames1[i], shortNames2[i], name=Names[i],
					interaction1=c(interactions11[i], interactions12[i]),
					interaction2=c(interactions21[i], interactions22[i]),
					type=Types[i], character=TRUE, verbose=FALSE)
			}
			else
			{
				effs <- includeInteraction(effs,
		shortNames1[i], shortNames2[i], shortNames3[i], name=Names[i],
		interaction1=c(interactions11[i], interactions12[i], interactions13[i]),
		interaction2=c(interactions21[i], interactions22[i], interactions23[i]),
					type=Types[i], character=TRUE, verbose=FALSE)
			}
		}
	}
	# now continue with columns initialValue and fix effs.
	effs$initialValue[effs$include & (!effs$basicRate)]	<-
			prevReqEffects$initialValue[
		prevReqEffects$include & (!prevReqEffects$basicRate)]
	effs$initialValue[effs$basicRate] <- prevReqEffects$initialValue[
		(prevReqEffects$basicRate) & (prevReqEffects$group == ii)]
	effs$fix[effs$include & (!effs$basicRate)] <-
		(!prevReqEffects$randomEffects | prevReqEffects$fix)[
		prevReqEffects$include & (!prevReqEffects$basicRate)]
	effs$fix[effs$basicRate] <-
		prevReqEffects$fix[prevReqEffects$basicRate & (prevReqEffects$group == ii)]
	effs
} # end projectEffects
##@endBayes algorithms do set up for Bayesian model

##@bayesThreads internal multi_siena: number of threads (nbrNodes)
bayesThreads <- function(z)
{
	if (is.null(z$bayesThreads)) 1L else as.integer(z$bayesThreads)
}

##@bayesMember internal multi_siena: c(member (0-based), number of members)
## of the population of adaptive direction sampling whose stored chains are
## used; c(0, 1), the last stored chains, without it.
bayesMember <- function(z)
{
	if (is.null(z$adsMember)) c(0L, 1L) else
		as.integer(c(z$adsMember, z$adsChains))
}

##@bayesChainSteps internal multi_siena: MH steps for the chains of all
## groups and periods in one call, with the parameters z$thetaMat;
## in threads if nbrNodes >= 2.
## Returns list(accepts, rejects, aborts), one element per row of z$callGrid,
## as mlPeriod gives them.
bayesChainSteps <- function(z)
{
	f <- FRANstore()
	callGrid <- z$callGrid
	storage.mode(callGrid) <- "integer"
	ans <- .Call(C_bayesChainSteps, PACKAGE=pkgname, f$pData, f$pModel,
		f$myeffects, z$thetaMat, callGrid,
		as.integer(rep_len(z$nrunMH, nrow(callGrid))), bayesThreads(z),
		bayesMember(z))
	names(ans) <- c("accepts", "rejects", "aborts")
	ans
}

##@bayesChainStepsAll internal multi_siena: bayesChainSteps for all members
## of the population of adaptive direction sampling in one call, member k
## with the parameters thetaMats[[k]]. The rows of the result are those of
## z$callGrid for member 1, then for member 2, ...
bayesChainStepsAll <- function(z, thetaMats)
{
	f <- FRANstore()
	K <- length(thetaMats)
	nr <- nrow(z$callGrid)
	callGrid <- cbind(z$callGrid[rep(seq_len(nr), K), 1:2, drop=FALSE],
		rep(seq_len(K), each=nr))
	storage.mode(callGrid) <- "integer"
	ans <- .Call(C_bayesChainSteps, PACKAGE=pkgname, f$pData, f$pModel,
		f$myeffects, do.call(rbind, thetaMats), callGrid,
		as.integer(rep_len(rep_len(z$nrunMH, nr), nrow(callGrid))),
		bayesThreads(z), c(0L, as.integer(K)))
	names(ans) <- c("accepts", "rejects", "aborts")
	ans
}

##@bayesLoglik internal multi_siena: log likelihood per group of the stored
## chains, with the parameters z$thetaMat;
## as getProbabilitiesFromC(z)[[1]], in threads if nbrNodes >= 2.
bayesLoglik <- function(z)
{
	f <- FRANstore()
	callGrid <- z$callGrid
	storage.mode(callGrid) <- "integer"
	logprob <- .Call(C_bayesLoglik, PACKAGE=pkgname, f$pData, f$pModel,
		f$myeffects, z$thetaMat, callGrid, bayesThreads(z), bayesMember(z),
		FALSE)
	# Sum the log probabilities for the periods corresponding to each group
	sapply(1:z$nGroup, function(i){sum(logprob[callGrid[,1]==i])})
}

##@bayesScores internal multi_siena: scores (parameters x rows of
## z$callGrid) of the last stored chains, with the parameters z$thetaMat;
## as getProbabilitiesFromC(z, getScores=TRUE)[[2]], in threads if
## nbrNodes >= 2.
bayesScores <- function(z)
{
	f <- FRANstore()
	callGrid <- z$callGrid
	storage.mode(callGrid) <- "integer"
	.Call(C_bayesLoglik, PACKAGE=pkgname, f$pData, f$pModel,
		f$myeffects, z$thetaMat, callGrid, bayesThreads(z), c(0L, 1L),
		TRUE)[[2]]
}

##@flattenChains algorithms converts a nested list of chains to a single list
flattenChains <- function(zz)
{
		for (i in seq_along(zz)) ##group
		{
			for (j in seq_along(zz[[i]])) ## period
			{
				attr(zz[[i]][[j]], "group") <- i
				attr(zz[[i]][[j]], "period") <- j
			}
		}
	zz <- do.call(c, zz)
	zz
}

##@bayesRefGroup internal multi_siena: the reference group, the first one
## with the largest number of basic rate parameters (most periods); the
## parameter vector of every group (ThinParameters[, g, ], mu, Sigma) has
## the elements of this group. 1 for objects from before this was added.
bayesRefGroup <- function(z)
{
	if (is.null(z$refGroup)) 1L else z$refGroup
}

##@bayesGroupSlots internal multi_siena: for group g, the column of thetaMat
## of every element of the group's parameter vector (the elements of the
## reference group; rates matched by dependent variable and period within
## the group); NA for a period that group g does not have (its rate is a
## latent parameter, z$latent). With equal numbers of periods these are the
## non-NA columns of thetaMat[g, ], in their order, as before.
bayesGroupSlots <- function(z, g)
{
	if (!is.null(z$groupSlots)) z$groupSlots[[g]] else
		which(!is.na(z$thetaMat[g, ]))
}

##@bayesGroupParameters internal multi_siena: matrix (groups x elements of
## the parameter vector) of the parameters of all groups: from theta (as
## thetaMat), and for the periods a group does not have from latent (as
## z$latent: same dimensions as the result, NA except for these).
bayesGroupParameters <- function(z, theta=z$thetaMat, latent=z$latent)
{
	do.call(rbind, lapply(seq_len(z$nGroup), function(g)
	{
		idx <- bayesGroupSlots(z, g)
		ok <- !is.na(idx)
		v <- rep(NA_real_, length(idx))
		v[ok] <- theta[g, idx[ok]]
		if (!is.null(latent) && any(!ok))
		{
			v[!ok] <- latent[g, !ok]
		}
		v
	}))
}

##@bayesRateMap internal multi_siena: the columns of thetaMat (cols) of the
## basic rates of group g and the corresponding elements of its parameter
## vector (slots; ThinParameters[, g, slots]).
bayesRateMap <- function(z, g)
{
	slots <- which(!z$generalParametersInGroup)
	# (Step 29, potential bug 19 fixed) paired by dependent variable and
	# period (groupSlots); ratePositions is ordered by period, then
	# dependent variable, the slots by dependent variable, then period.
	# Objects from before Step 28 have no groupSlots and equal numbers of
	# periods: their slots are the group's rate columns in column order.
	cols <- if (!is.null(z$groupSlots)) z$groupSlots[[g]][slots] else
		sort(z$ratePositions[[g]])
	ok <- !is.na(cols)
	list(cols=cols[ok], slots=slots[ok])
}

##@cholSafe internal multi_siena: upper Cholesky factor of a covariance
## matrix; if that fails (semidefinite), of the matrix plus a small ridge
cholSafe <- function(S)
{
	S <- as.matrix(S)
	if (nrow(S) == 0)
	{
		return(S)
	}
	R <- tryCatch(chol(S), error=function(e) NULL)
	if (is.null(R))
	{
		ridge <- max(1e-10, 1e-8 * mean(abs(diag(S))))
		R <- chol(S + diag(ridge, nrow(S)))
	}
	R
}

##@rmvnormChol internal multi_siena: one draw from N(0, scale * S),
## R = chol(S) (Step 27: instead of mvrnorm, whose eigen decomposition makes
## the draw depend on the signs of the eigenvectors, which change with
## last-bit differences of S)
rmvnormChol <- function(R, scale=1)
{
	sqrt(scale) * drop(crossprod(R, rnorm(nrow(R))))
}

##@dmvnorm algorithms calculates log multivariate normal density
##inefficient: should not call mahalanobis and eigen with same sigma repeatedly
dmvnorm <- function(x, mean , sigma)
{
	if (is.vector(x))
	{
		x <- matrix(x, ncol=length(x))
	}
	evs <- eigen(sigma, symmetric=TRUE, only.values=TRUE)$values
	if (min(evs)< 1e-8)
	{
		warning('singular covariance matrix in dmvnorm', noBreaks. = TRUE)
		dmvn <- -Inf
	}
	else
	{
		distval <- mahalanobis(x, center=mean, cov=sigma)
		logdet <- sum(log(evs))
		dmvn <- -(ncol(x) * log(2 * pi) + logdet + distval) / 2
	}
	dmvn
}

##@dmvnorm2 algorithms calculates log multivariate normal density
##more efficient: uses previously computed ingredients for mahalanobis and eigen
dmvnorm2 <- function(x, mean , evs, sigma.inv)
{
	if (is.vector(x))
	{
		x <- matrix(x, ncol=length(x))
	}
	if (min(evs)< 1e-8)
	{
		warning('singular covariance matrix in dmvnorm2', noBreaks. = TRUE)
		dmvn <- -Inf
	}
	else
	{
		distval <- mahalanobis(x, center=mean, cov=sigma.inv, inverted=TRUE)
		logdet <- sum(log(evs))
		dmvn <- -(ncol(x) * log(2 * pi) + logdet + distval) / 2
	}
	dmvn
}

##@multi_glue combines two sienaBayesFit into one
multi_glue <- function(z1,z2,nwarm2=0){
	z <- list()
	dif <- FALSE
	difs <- FALSE
	nstart2 <- nwarm2+1
	d1 <- sum(!is.na(z1$ThinPosteriorMu[,1]))
	d2 <- sum(!is.na(z2$ThinPosteriorMu[,1]))
	if (nstart2 > d2){stop("Insufficient data in z2.")}
	sienaMessage("Use iterations", 1, "to", d1, "from the first object,")
	sienaMessage("and", nstart2, "to", d2, "from the second object.\n")
	z$ThinPosteriorMu <-
		rbind(z1$ThinPosteriorMu[1:d1,,drop=FALSE],
				z2$ThinPosteriorMu[nstart2:d2,,drop=FALSE])
	z$ThinPosteriorEta	<-
		rbind(z1$ThinPosteriorEta[1:d1,,drop=FALSE],
				z2$ThinPosteriorEta[nstart2:d2,,drop=FALSE])
	z$ThinPosteriorSigma  <-
		array(NA, c(d1+d2-nwarm2, dim(z1$ThinPosteriorSigma)[c(2,3)]))
	z$ThinPosteriorSigma[1:d1,,] <- z1$ThinPosteriorSigma[1:d1,,,drop=FALSE]
	z$ThinPosteriorSigma[(d1+1):(d1+d2-nwarm2),,] <-
		z2$ThinPosteriorSigma[nstart2:d2,,,drop=FALSE]
	z$ThinParameters  <-
		array(NA, c(d1+d2-nwarm2, dim(z1$ThinParameters)[c(2,3)]))
	z$ThinParameters[1:d1,,] <- z1$ThinParameters[1:d1,,,drop=FALSE]
	z$ThinParameters[(d1+1):(d1+d2-nwarm2),,] <-
		z2$ThinParameters[nstart2:d2,,,drop=FALSE]
	z$ThinBayesAcceptances <-
		rbind(z1$ThinBayesAcceptances[1:d1,,drop=FALSE],
				z2$ThinBayesAcceptances[nstart2:d2,,drop=FALSE])
	z$startingDate <- z1$startingDate
	z$pp <- z1$pp
	z$cconditional <- z1$cconditional
	z$rate <- z1$rate
	z$nImproveMH  <- z1$nImproveMH
	z$nwarm	 <- z1$nwarm
	z$nmain	 <- d1 + z1$nwarm + d2 - nwarm2
	sienaMessage("The new object has", z$nwarm, "warming iterations ")
	sienaMessage("and", z$nmain, "main iterations.\n")
	what <- ''
	if (all(z1$mult == z2$mult))
	{
		z$mult <- z1$mult
	}
	else
	{
		dif <- TRUE
		what <- 'mult;'
	}
	if (z1$nrunMHBatches == z2$nrunMHBatches)
	{
		z$nrunMHBatches <- z1$nrunMHBatches
	}
	else
	{
		difs <- TRUE
		what <- paste(what, 'nrunMHBatches;')
	}
	if (z1$nSampConst == z2$nSampConst)
	{
		z$nSampConst <- z1$nSampConst
	}
	else
	{
		difs <- TRUE
		what <- paste(what, 'nSampConst;')
	}
	if (z1$nSampVarying == z2$nSampVarying)
	{
		z$nSampVarying <- z1$nSampVarying
	}
	else
	{
		difs <- TRUE
		what <- paste(what, 'nSampVarying;')
	}
	if (z1$nSampRates == z2$nSampRates)
	{
		z$nSampRates <- z1$nSampRates
	}
	else
	{
		difs <- TRUE
		what <- paste(what, 'nSampRates;')
	}
	if (all(z1$fix == z2$fix))
	{
		z$fix <- z1$fix
	}
	else
	{
		dif <- TRUE
		what <- paste(what, 'fix')
	}
	if (all(z1$effectName == z2$effectName))
	{
		z$effectName <- z1$effectName
	}
	else
	{
		dif <- TRUE
		what <- paste(what, 'effectName;')
	}
	if (all(z1$effectDepvar == z2$effectDepvar))
	{
		z$effectDepvar <- z1$effectDepvar
	}
	else
	{
		dif <- TRUE
		what <- paste(what, 'effectDepvar;')
	}
	if (all(z1$groupNames == z2$groupNames))
	{
		z$groupNames <- z1$groupNames
	}
	else
	{
		dif <- TRUE
		what <- paste(what, 'groupNames;')
	}
	if (all(z1$ratesInVarying == z2$ratesInVarying))
	{
		z$ratesInVarying <- z1$ratesInVarying
	}
	else
	{
		dif <- TRUE
		what <- paste(what, 'ratesInVarying;')
	}
	if (z1$TruNumPars == z2$TruNumPars)
	{
		z$TruNumPars <- z1$TruNumPars
	}
	else
	{
		dif <- TRUE
		what <- paste(what, 'TruNumPars;')
	}
	if (dif)
	{
		stop(paste("The two objects do not have the same specification. Difference in:", what))
	}
	if (difs)
	{
		warning(paste("The two objects do not have the same specification. Difference in:", what))
	}
	# (what has only the differences in the prior; before, it also had
	# those warned about above)
	what <- ''
	consider <- rep(TRUE, z1$p1)
	if (z1$priorRatesFromData >= 1)
	{
		# (Step 29: z1$rates does not exist, so nothing was excluded and
		# objects with data-dependent rate priors could not be glued;
		# priorRatesFromData = 1 is data-dependent too: means and covariance
		# of the initial estimates of the rates)
		consider[z1$ratesInVarying] <- FALSE
	}
	if (all(z1$priorMu[consider] == z2$priorMu[consider]))
	{
		z$priorMu <- z1$priorMu
	}
	else
	{
		dif <- TRUE
		what <- paste(what, 'priorMu;')
	}
	if (all(z1$priorSigma[consider,consider] == z2$priorSigma[consider,consider]))
	{
		z$priorSigma <- z1$priorSigma
	}
	else
	{
		dif <- TRUE
		what <- paste(what, 'priorSigma;')
	}
	if (z1$priorKappa == z2$priorKappa)
	{
		z$priorKappa <- z1$priorKappa
	}
	else
	{
		dif <- TRUE
		what <- paste(what, 'priorKappa;')
	}
	if ((!is.null(z1$anyPriorEta)) && (!is.null(z2$anyPriorEta)))
	{
		if (z1$anyPriorEta == z2$anyPriorEta)
		{
			z$anyPriorEta <- z1$anyPriorEta
			if	((all(z1$set2prior == z2$set2prior))
					& (all(z1$priorInfoEta == z2$priorInfoEta)))
			{
				z$set2prior    <- z1$set2prior
				z$priorInfoEta <- z1$priorInfoEta
				z$priorPrecFactor <- z1$priorPrecFactor
				z$priorMeanEta <- z1$priorMeanEta
				z$priorSigEta  <- z1$priorSigEta
				z$priorMuEta   <- z1$priorMuEta
				z$priorKappa   <- z1$priorKappa
				z$priorDf      <- z1$priorDf
			}
			else
			{
				dif <- TRUE
				what <- paste(what, 'priorEta;')
			}
		}
		else
		{
			dif <- TRUE
			what <- paste(what, 'priorEta;')
		}
	}
	if (z1$priorDf == z2$priorDf)
	{
		z$priorDf <- z1$priorDf
	}
	else
	{
		dif <- TRUE
		what <- paste(what, 'priorDf;')
	}
	if (z1$priorRatesFromData == z2$priorRatesFromData)
	{
		z$priorRatesFromData <- z1$priorRatesFromData
	}
	else
	{
		dif <- TRUE
		what <- paste(what, 'priorRatesFromData;')
	}
	if (z1$incidentalBasicRates == z2$incidentalBasicRates)
	{
		z$incidentalBasicRates <- z1$incidentalBasicRates
	}
	else
	{
		dif <- TRUE
		what <- paste(what, 'incidentalBasicRates;')
	}
	if (dif)
	{
		stop(paste("The two objects do not have the same prior. Difference in:", what))
	}
	z$initialResults <- z1$initialResults
	z$nGroup <- z1$nGroup
	z$set1	<- z1$set1
	z$set2	<- z1$set2
	z$p1  <- z1$p1
	z$p2  <- z1$p2
	z$f <- z1$f
	z$effects <- z1$effects
	z$requestedEffects <- z1$requestedEffects
	z$basicRate	 <- z1$basicRate
	z$ratePositions	 <- z1$ratePositions
	z$rateParameterPosition	 <- z1$rateParameterPosition
	z$objectiveInVarying  <- z1$objectiveInVarying
	z$generalParametersInGroup <- z1$generalParametersInGroup
	z$varyingParametersInGroup	<- z1$varyingParametersInGroup
	z$randomParametersInGroup  <- z1$randomParametersInGroup
	z$varyingGeneralParametersInGroup  <- z1$varyingGeneralParametersInGroup
	z$varyingObjectiveParameters <- z1$varyingObjectiveParameters
	z$varyingInEstimated <- z1$varyingInEstimated
	z$incidentalBasicRates <- z1$incidentalBasicRates
	z$varyingNonRateInEstimated <- z1$varyingNonRateInEstimated
	z$ratesInVarying <- z1$ratesInVarying
	# (Step 29) groups with different numbers of periods (Step 28)
	if (!identical(z1$groupSlots, z2$groupSlots))
	{
		stop("The two objects do not have the same groups and periods.")
	}
	z$refGroup <- z1$refGroup
	z$groupSlots <- z1$groupSlots
	z$anyLatent <- z1$anyLatent
	z$latent <- z2$latent
	z$TruNumParsPlus <- z1$TruNumParsPlus
	z$thetaMat <- z2$thetaMat
	z$theta <- (d1*z1$theta + (d2 - nstart2 + 1)*z2$theta)/(d1 + d2 - nstart2 + 1)
	class(z) <- "sienaBayesFit"
	attr(z, "version") <- packageDescription(pkgname, fields = "Version")
	z
}

##@protectedInverse inverse of p.s.d matrix
protectedInverse <- function(x, delta0){
	if (inherits(try(xinv <- chol2inv(chol(x)),
		silent=TRUE), "try-error"))
	{
	# Now make this x positive definite, if it is not.
	# See function correctMatrix for a more extensive treatment of the same.
	# Adapted from function make.positive.definite in package corpcor
	# which uses a method by Higham (Linear Algebra Appl 1988)
	# but changed to make the matrix positive definite (psd)
	# instead of nonnegative definite.
	# The idea is to left-truncate all eigenvalues to delta0.
		es <- eigen(x)
		esv <- es$values
		message("protectedInverse: Eigenvalues Sigma = ",  noquote(paste(sort(esv)," ")))
		# (also if no eigenvalue is below delta0, but chol() failed
		# numerically: then xinv was not defined)
		tau <- pmax(delta0, esv)
		xinv <- es$vectors %*% diag(1/tau, dim(x)[1]) %*% t(es$vectors)
	}
	xinv
}

##@trafo link function rates
# the log link is too strong!
# If the trafo is changed, then in print.summary.sienaBayesFit
# the note about the scale of the basic rate parameters
# must be changed correspondingly.
#trafo <- function(x){ifelse(x<0.01, 0.1, sqrt(x))}
trafo <- function(x){ifelse(x<0.01, 0.01, x)}
##@antitrafo inverse link function rates
#antitrafo <- function(x){x^2}
antitrafo <- function(x){x}
##@devtrafo derivative link function rates
#devtrafo <- function(x){ifelse(x<0.01, 0.05, 1/(2*sqrt(x)))}
devtrafo <- function(x){1}

