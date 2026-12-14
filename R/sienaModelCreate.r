#/******************************************************************************
# * SIENA: Simulation Investigation for Empirical Network Analysis
# *
# * Web: https://www.stats.ox.ac.uk/~snijders/siena
# *
# * File: sienaModelCreate.r
# *
# * Description: This module contains the function for creating model objects.
# *
# *****************************************************************************/


##@set_model_saom ModelCreate
set_model_saom <- function(modelType=NULL, behModelType=NULL,
						MaxDegree = NULL, Offset = NULL)
# Sets details of SAOM model specification
{
	model <- list()
	if (!is.null(modelType))
	{
		if (any(!(modelType %in% 1:11)))
		{
			stop('modelType can only have integer values from 1 to 11')
		}
		if (any(is.null(names(modelType))))
		{
			stop('modelType must have names of dependent networks')
		}
		model$modelType <- modelType
	}
	if (!is.null(behModelType))
	{
		if (any(!(behModelType %in% c(1,2))))
		{
			warning('behModelType can only have values 1 or 2; other values changed to 1')
			## (the changed values were overwritten by the given ones below)
			behModelType[!(behModelType %in% c(1,2))] <- 1
		}
		if (any(is.null(names(behModelType))))
		{
			stop('behModelType must have names of dependent behavioral variables')
		}
		model$behModelType <- behModelType
	}
	model$MaxDegree <- MaxDegree
	if (!is.null(Offset))
	{
		if (any(is.null(names(Offset))))
		{
			stop('Offset must have names of dependent behavioral variables')
		}
		model$UniversalOffset <- Offset
	}
	class(model) <- "sienaModel"
	attr(model, "version") <- packageDescription(pkgname, fields = "Version")
	model
}


##@set_algorithm_saom ModelCreate
set_algorithm_saom <- function(
# Sets SAOM estimation procedure:
	maxlike = FALSE, gmm = FALSE,
	cond = NA, condvarno = 0, condname = "",
	simOnly = FALSE,
	targets = NULL, thetaValues = NULL, 
	seed = NULL,
# Specification of Robbins Monro algorithm:
	n3 = 1000, nsub = 4, n2start = NULL, firstg = 0.2, reduceg = 0.5,
	truncation = 5, doubleAveraging = 0,
	diagonalize = 0.2*!maxlike, standardizeVar = (diagonalize<1), dolby = TRUE,
	useStdInits = FALSE, findiff = FALSE,
# Specification of likelihood algorithm,
# relevant only for maximum likelihood and Bayesian estimation:
	mult=5, prML=1, maximumPermutationLength=40,
	minimumPermutationLength=2, initialPermutationLength=20, localML=FALSE,
# Length of phase 1 (at the end, so that positional calls are unchanged):
	n1 = NULL)
# Note: sienaModelCreate also contains the keyword `fn`,
# which allows to use a function for one simulation step in the RM algorithm
# different from "simstats0c" and "maxlikec".
{
	model <- list()
	model$maxlike <- maxlike
	model$gmm <- gmm
	if (maxlike)
	{
		model$FRANname <- "maxlikec"
		if (is.na(cond))
		{
			cond <- FALSE
		}
		if (cond)
		{
			stop("Conditional estimation is not possible with ",
				"maximum likelihood estimation")
		}
		if (findiff)
		{
			stop("Finite differences estimation of derivatives ",
				"is not possible with maximum likelihood estimation")
		}
	}
	else
	{
		model$FRANname <- "simstats0c"
	}
	model$cconditional <- cond
	if (!is.na(cond) && cond && condvarno == 0 && condname == "")
	{
		model$condvarno <-  1
		model$condname <- ""
	}
	else
	{
		model$condvarno <-  condvarno
		model$condname <- condname
	}
	model$simOnly <- simOnly
	model$targets <- targets
	## create theta values for phase 3, if necessary
	if (is.null(thetaValues))
	{
		model$thetaValues <- NULL
		model$thetaFromFile <- FALSE
	}
	else
	{
		if (!model$simOnly)
		{
			stop("Inconsistent combination simOnly - thetaValues: ",
				"thetaValues was given, but simOnly was not specified.",
				call. = FALSE)
		}
		if (!is.matrix(thetaValues))
		{
			stop('thetaValues should be a matrix.')
		}
		model$thetaValues <- thetaValues
		model$thetaFromFile <- TRUE
	}
	model$useStdInits <- useStdInits
	model$checktime <- TRUE
	model$n3 <- n3
	model$firstg <- firstg
	model$reduceg <- reduceg
	model$maxrat <- 1.0
	model$normSetRates <- FALSE
	model$FinDiff.method <-  findiff
	model$nsub <- nsub
	model$n2start <- n2start
	model$n1 <- checkPhase1Length(n1)
	model$dolby <- (dolby && (!maxlike)&& (!gmm))
	if (diagonalize < 0) {diagonalize <- 0}
	if (diagonalize > 1) {diagonalize <- 1}
	model$diagg <- (diagonalize >= 0.9999)
	model$diagonalize <- diagonalize
	model$randomSeed <- seed
	model$mult <- mult
	model$prML <- prML
	if (length (prML) == 1)
	{
		if (prML <= 1) # old default
#	pridg=0.05, prcdg=0.05, prper=0.2, pripr=0.3, prdpr=0.3,
#	prirms=0.05, prdrms=0.05,
		{
			model$pridg <-  0.05   # insert diagonal
			model$prcdg <-  0.05   # cancel diagonal
			model$prper <-  0.2    # permute
			model$pripr <-  0.3    # insert permute (CCP)
			model$prdpr <-  0.3    # delete permute (CCP)
			model$prirms <- 0.05   # insert random missing
			model$prdrms <- 0.05   # delete random missing
			# prob(move) = 0
		}
		else  # prML == 2
		{
			model$pridg <-  0.05   # insert diagonal
			model$prcdg <-  0.05   # cancel diagonal
			model$prper <-  0      # permute
			model$pripr <-  0.3    # insert permute (CCP)
			model$prdpr <-  0.3    # delete permute (CCP)
			model$prirms <- 0.05   # insert random missing
			model$prdrms <- 0.05   # delete random missing
			# prob(move) = 0.2
		}
	}
	else
	{
		if (length(prML) != 7)
		{
			stop("prML should have length 1 or 7")
		}
		if ((sum(prML)> 1) | (min(prML) < 0))
		{
			stop("prML, if given as a 7-vector, should have nonnegative numbers with sum <= 1")
		}
		model$pridg <- prML[1]    # insert diagonal
		model$prcdg <- prML[2]    # cancel diagonal
		model$prper <- prML[3]    # permute
		model$pripr <- prML[4]    # insert permute (CCP)
		model$prdpr <- prML[5]    # delete permute (CCP)
		model$prirms <- prML[6]   # insert random missing
		model$prdrms <- prML[7]   # delete random missing
	}
	model$maximumPermutationLength <- maximumPermutationLength
	model$minimumPermutationLength <- minimumPermutationLength
	model$initialPermutationLength <- initialPermutationLength
	model$truncation <- truncation
	model$doubleAveraging <- doubleAveraging
	model$localML <- localML
	# The following options are used only in phase2.r.
	model$standardizeWithTruncation <- standardizeVar
	model$standardizeVar <- standardizeVar
	# The difference between these two is a hidden, non-documented option,
	# which perhaps could be tried out.
	model$noAggregation <- FALSE
	# This also is a hidden, non-documented option, perhaps for being tried out.
	#  \item{noAggregation}{Logical:
	#   do not replace current parameter value after subphase 1
	#   by the mean over subphase 1, if some quasi-autocorrelation
	#   then is larger than .5. May be helpful if initial value was very far away.
	class(model) <- "sienaAlgorithmSettings"
	attr(model, "version") <- packageDescription(pkgname, fields = "Version")
	model
}


##@checkPhase1Length ModelCreate
## n1: number of iterations in phase 1; NULL for the default (7 + 3p for the
## method of moments and maximum likelihood, 100 + 7p for GMoM).
checkPhase1Length <- function(n1)
{
	if (is.null(n1))
	{
		return(NULL)
	}
	if (!is.numeric(n1) || length(n1) != 1 || is.na(n1) || n1 < 10 ||
		n1 != round(n1))
	{
		stop("n1 (the number of iterations in phase 1) should be NULL ",
			"or a whole number of at least 10", call. = FALSE)
	}
	as.integer(n1)
}


##@set_output_saom ModelCreate
set_output_saom <- function(outputName=NULL, lessMem=FALSE,
	returnThetas=FALSE, 
#	returnDeps=FALSE, Now in ... for siena
	returnChains=FALSE, returnDataFrame=FALSE,
	returnChangeContributions=FALSE)
# Sets output options for SAOM estimation.
# How is it with returnLoglik?
# Can be put in ... or here
{
	model <- list()
	model$outputName <- outputName
	model$projname <- outputName
	model$sf2.byIteration <- !lessMem
	model$returnThetas=returnThetas
#	model$returnDeps=returnDeps
	model$returnChains=returnChains
	model$returnDataFrame=returnDataFrame
	if (returnDataFrame & ( !returnChains))
	{
		warning("Specifying returnDataFrame without returnChains has no effect")
	}
	model$returnChangeContributions=returnChangeContributions
	class(model) <- "sienaOutputOptions"
	attr(model, "version") <- packageDescription(pkgname, fields = "Version")
	model
}


##@sienaModelCreate ModelCreate
sienaModelCreate <- function(fn,
	projname="Siena", MaxDegree=NULL, Offset=NULL,
	useStdInits=FALSE,
	n3=1000, nsub=4, n2start = NULL, dolby=TRUE,
	maxlike=FALSE, gmm=FALSE, diagonalize=0.2*!maxlike,
	condvarno=0, condname='',
	firstg=0.2, reduceg=0.5, cond=NA, findiff=FALSE,  seed=NULL,
	prML=1,
#	pridg=0.05, prcdg=0.05, prper=0.2, pripr=0.3, prdpr=0.3,
#	prirms=0.05, prdrms=0.05,
	maximumPermutationLength=40,
	minimumPermutationLength=2, initialPermutationLength=20,
	modelType=NULL, behModelType=NULL, mult=5, simOnly=FALSE, localML=FALSE,
	truncation=5, doubleAveraging=0, standardizeVar=(diagonalize<1),
	lessMem=FALSE, silent=FALSE, n1=NULL)
{
	model <- NULL
	checking <- any(grepl("_R_CHECK", names(Sys.getenv())))
	fromTransformFunction <- (exists("FromTransformScript", parent.frame()))
# TRUE means that this function was called from TransformScript,
# and then FromTransformScript is TRUE.
# This will lead to output that can be written to file.
	if (fromTransformFunction)
	{
		silent <- TRUE
	}
	if (maxlike && any(MaxDegree > 0))
	{
		warning("maxlike and MaxDegree are incompatible")
	}
	if (is.null(projname) | checking)
	{
		model$projname <- tempfile("Siena")
		if (!silent)
		{
			if (checking)
			{
	sienaMessage('If you use this algorithm object, siena07 will create/use an output file',
				paste('Siena','.txt',sep=''),'.\n')
			}
				else
			{
	sienaMessage('If you use this algorithm object, siena07 will create/use an output file',
				paste(model$projname,'.txt',sep=''),'.\n')
			sienaMessage('This is a temporary file for this R session.\n')
			}
		}
	}
	else
	{
		if (is.character(projname))
		{
			model$projname <- projname
			if (!silent)
			{
			sienaMessage('If you use this algorithm object, siena07 will create/use an output file',
				paste(model$projname,'.txt',sep=''),'.\n')
			}
		}
		else
		{
			stop('projname should be a character string.')
		}
	}
	model$useStdInits <- useStdInits
	model$checktime <- TRUE
	if (fromTransformFunction)
	{
		model$n3 <- deparse1(substitute(n3))
	}
	else
	{
		model$n3 <- n3
	}
	model$firstg <- firstg
	model$reduceg <- reduceg
	model$maxrat <- 1.0
	model$normSetRates <- FALSE
	model$maxlike <- maxlike
	model$gmm <- gmm
	model$simOnly <- simOnly
	model$localML <- localML
	model$FRANname <- deparse(substitute(fn))
	if (maxlike)
	{
		if (missing(fn))
		{
			model$FRANname <- "maxlikec"
		}
		if (is.na(cond))
		{
			cond <- FALSE
		}
		if (cond)
		{
			stop("Conditional estimation is not possible with ",
				"maximum likelihood estimation")
		}
		if (findiff)
		{
			stop("Finite differences estimation of derivatives ",
				"is not possible with maximum likelihood estimation")
		}
	}
	else
	{
		if (missing(fn))
		{
			model$FRANname <- "simstats0c"
		}
	}
	model$cconditional <- cond
	if (!is.na(cond) && cond && condvarno == 0 && condname == "")
	{
		model$condvarno <-  1
		model$condname <- ""
	}
	else
	{
		model$condvarno <-  condvarno
		model$condname <- condname
	}
	model$FinDiff.method <-  findiff
	if (fromTransformFunction)
	{
		model$nsub <- deparse1(substitute(nsub))
	}
	else
	{
		model$nsub <- nsub
	}
	if (fromTransformFunction)
	{
		model$n2start <- deparse1(substitute(n2start))
	}
	else
	{
		model$n2start <- n2start
	}
	if (fromTransformFunction)
	{
		model$n1 <- deparse1(substitute(n1))
	}
	else
	{
		model$n1 <- checkPhase1Length(n1)
	}
	if (fromTransformFunction)
	{
		model$dolby <- deparse1(substitute(dolby))
	}
	else
	{
		model$dolby <- (dolby && (!maxlike)&& (!gmm))
	}	
	if (diagonalize < 0) {diagonalize <- 0}
	if (diagonalize > 1) {diagonalize <- 1}
	model$diagg <- (diagonalize >= 0.9999)
	model$diagonalize <- diagonalize

	if (!is.null(modelType))
	{
		if (any(!(modelType %in% 1:11)))
		{
			stop('modelType can only have integer values from 1 to 11')
		}
		if ((maxlike) & (any(modelType %in% 7:10)))
		{
			stop('Double step model type incompatible with maximum likelihood estimation')
		}
		if (any(is.null(names(modelType))))
		{
			stop('modelType must have names of dependent networks')
		}
		model$modelType <- modelType
	}
	if (!is.null(behModelType))
	{
		if (any(!(behModelType %in% c(1,2))))
		{
			warning('behModelType can only have values 1 or 2; other values changed to 1')
			## (the changed values were overwritten by the given ones below)
			behModelType[!(behModelType %in% c(1,2))] <- 1
		}
		if (any(is.null(names(behModelType))))
		{
			stop('behModelType must have names of dependent behavioral variables')
		}
		model$behModelType <- behModelType
	}
	model$MaxDegree <- MaxDegree
	if (!is.null(Offset))
	{
		if (any(is.null(names(Offset))))
		{
			stop('Offset must have names of dependent behavioral variables')
		}
		model$UniversalOffset <- Offset
	}
#	model$randomSeed <- seed
	
	if (fromTransformFunction)
	{
		model$randomSeed <- deparse1(substitute(seed))
	}
	else
	{
		model$randomSeed <- seed
	}
	model$prML <- prML
	if (length (prML) == 1)
	{
		if (prML <= 1) # old default
#	pridg=0.05, prcdg=0.05, prper=0.2, pripr=0.3, prdpr=0.3,
#	prirms=0.05, prdrms=0.05,
		{
			model$pridg <-  0.05   # insert diagonal
			model$prcdg <-  0.05   # cancel diagonal
			model$prper <-  0.2    # permute
			model$pripr <-  0.3    # insert permute (CCP)
			model$prdpr <-  0.3    # delete permute (CCP)
			model$prirms <- 0.05   # insert random missing
			model$prdrms <- 0.05   # delete random missing
			# prob(move) = 0
		}
		else  # prML == 2
		{
			model$pridg <-  0.05   # insert diagonal
			model$prcdg <-  0.05   # cancel diagonal
			model$prper <-  0      # permute
			model$pripr <-  0.3    # insert permute (CCP)
			model$prdpr <-  0.3    # delete permute (CCP)
			model$prirms <- 0.05   # insert random missing
			model$prdrms <- 0.05   # delete random missing
			# prob(move) = 0.2
		}
	}
	else
	{
		if (length(prML) != 7)
		{
			stop("prML should have length 1 or 7")
		}
		if ((sum(prML)> 1) | (min(prML) < 0))
		{
			stop("prML, if given as a 7-vector, should have nonnegative numbers with sum <= 1")
		}
		model$pridg <- prML[1]    # insert diagonal
		model$prcdg <- prML[2]    # cancel diagonal
		model$prper <- prML[3]    # permute
		model$pripr <- prML[4]    # insert permute (CCP)
		model$prdpr <- prML[5]    # delete permute (CCP)
		model$prirms <- prML[6]   # insert random missing
		model$prdrms <- prML[7]   # delete random missing
	}
	model$maximumPermutationLength <- maximumPermutationLength
	model$minimumPermutationLength <- minimumPermutationLength
	model$initialPermutationLength <- initialPermutationLength
	## TransformScript keeps the expression for mult if it cannot be found;
	## otherwise the value (mult = 2*3 gave a call, and a variable of the
	## calling function a symbol)
	if (fromTransformFunction && !exists(deparse1(substitute(mult))))
	{
		model$mult <- substitute(mult)
	}
	else
	{
		model$mult <- mult
	}
	model$truncation <- truncation
	model$doubleAveraging <- doubleAveraging
	model$sf2.byIteration <- !lessMem
	model$standardizeWithTruncation <- standardizeVar
	model$standardizeVar <- standardizeVar
	# The difference between these two is a hidden, non-documented option,
	# perhaps for being tried out
	# by later modification of the sienaAlgorithm object.
	model$noAggregation <- FALSE
	# This also is a hidden, non-documented option, perhaps for being tried out.
	#  \item{noAggregation}{Logical:
	#   do not replace current parameter value after subphase 1
	#   by the mean over subphase 1, if some quasi-autocorrelation
	#   then is larger than .5. May be helpful if initial value was very far away.
	# The two options model$noAggregation and model$standardizeWithTruncation
	# are used only in phase2.r.
	class(model) <- "sienaAlgorithm"
	attr(model, "version") <- packageDescription(pkgname, fields = "Version")
	model
}

##@sienaAlgorithmCreate DataCreate
sienaAlgorithmCreate <- sienaModelCreate

##@ModelTypeStrings DataCreate
ModelTypeStrings <- function(i){
	if (length(i) == 1 && i %in% 1:11)
		switch(i,
			"Standard actor-oriented model",
			"Forcing model",
			"Initiative model",
			"Pairwise forcing model",
			"Pairwise mutual model",
			"Pairwise joint model",
			"Double Step Model 0.25",
			"Double Step Model 0.50",
			"Double Step Model 0.75",
			"Double Step Model 1.00",
			"Contemporaneous evaluation statistics model")
	else ""
}

##@BehaviorModelTypeStrings DataCreate
BehaviorModelTypeStrings <- function(i){
	if (length(i) == 1 && i %in% 1:2)
		switch(i,
			"Standard behavior actor-oriented model ('restrict')",
			"Boundary-absorbing behavior model")
	else ""
}
