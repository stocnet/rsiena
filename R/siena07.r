##/*****************************************************************************
## * SIENA: Simulation Investigation for Empirical Network Analysis
## *
## * Web: https://www.stats.ox.ac.uk/~snijders/siena
## *
## * File: siena07.r
## *
## * Description: This file contains the main controlling module for the
## * estimation.
## * Also contains utility functions used within siena07
## ****************************************************************************/

##@siena estimation
siena <- function(data = NULL, effects = NULL,
	control_model = NULL, control_algo = NULL, control_out = NULL,
	thetaBound = 50,
	returnDeps = FALSE,
	batch = FALSE, verbose = FALSE, silent = TRUE,
	initC = TRUE,
	nbrNodes = 1,
	clusterString = rep("localhost", nbrNodes),
	clusterType = c("PSOCK", "FORK"), cl = NULL, ...)
{
	exitfn <- function()
	{
		 if (!is.batch())
		{
		  tcltk::tkdestroy(tkvars$tt)
		}
		## close the report file
		Report(closefiles=TRUE)
		RNGkind("default")
	}
	on.exit(exitfn())

	checking <- any(grepl("_R_CHECK", names(Sys.getenv())))

	# (deparse1: deparse() gives several strings for a long expression, and
	# the check for a pipe below then stopped)
	dataName <- deparse1(substitute(data))
	if (dataName=="") # impossible?
	{
		dataName <- "Siena"
	}

	if (!inherits(effects, "sienaEffects"))
	{
		stop("effects should be an RSiena effects object")
	}
	if (!inherits(data, "sienadata") && !inherits(data, "siena"))
	{
		stop("data should be a siena data structure")
	}
# "siena" is added here, because in pre-1.6.0 versions
# this was the class name that now is defined as "sienadata".


	if (is.null(control_model))
	{
		control_model <- set_model_saom()
	}
	if (is.null(control_algo))
	{
		control_algo <- set_algorithm_saom()
	}
	if (is.null(control_out))
	{
		control_out <- set_output_saom()
	}
	if (is.null(control_out$outputName))
	{
		if (checking)
		{
			control_out$outputName <- tempfile("Siena")
#			cat('siena will create/use an output file',
#				paste('Siena','.txt',sep=''),'.\n')
#			cat('This is a temporary file for this R session.\n')
		}
		else
		{
			if (grepl("%>%|\\|>", dataName[[1]]))
			{
				stop("For piped data, you need to give an outputName in the output control object.")
			}				
			control_out$outputName <- paste(dataName, "_out", sep="")
			if (!silent)
			{
				sienaMessage('siena will create/use an output file',
					paste(control_out$outputName,'.txt',sep=''),'.\n')
			}
		}
		control_out$projname <- control_out$outputName
	}
	if (control_algo$maxlike)
	{
		if (!is.null(control_model$MaxDegree))
		{
			if (any(control_model$MaxDegree > 0))
			{
				stop("maxlike and MaxDegree are incompatible")
			}
		}
		if (control_algo$FinDiff.method)
		{
			stop("Finite differences estimation of derivatives ",
				"is not possible with maximum likelihood estimation")
		}
	}

	# If the user is passing clusters through -cl- then use them, with
	# nbrNodes the number of nodes (nbrNodes kept its default 1 with cl,
	# so that the simulations per iteration and the gain did not follow the
	# cluster)
	useCluster <- (nbrNodes >= 2) || length(cl)
	if (length(cl))
	{
		nbrNodes <- length(cl)
	}

	time0 <-  proc.time()['elapsed']
	z <- list() ## z is the object for all control information which may change.
	z$newNames <- TRUE
	z$thetaBound <- thetaBound
	# (the checks for maxlike were here a second time, where any MaxDegree,
	# also 0, stopped)
	x <- c(control_model, control_algo, control_out)
	x$nbrNodes <- nbrNodes
	class(x) <- "sienaAlgorithmSettings"
# Note that, if this call of siena comes from sienaBayes,
# there will also be components control_algo$fromBayes
# and control_algo$ddfra
	z$returnThetas <- control_out$returnThetas

	clusterIter <- !control_algo$maxlike
			# clusterIter = clustering for parallelization goes by iteration
	if (useCluster)
	{
		if (!length(cl))
		{
			clusterType <- match.arg(clusterType)
			if (.Platform$OS.type == "windows" && clusterType != "PSOCK")
			{
				stop("cannot use forking processes on Windows")
			}
		}
		if (clusterIter)
		{
			z$nodeScale <- nodeScaling(nbrNodes)
			x$firstg <- control_algo$firstg * z$nodeScale
			z$int <- nbrNodes
			z$int2 <- 1
		}
		else
		{
			z$int <- 1
			z$int2 <- nbrNodes
		}
	}
	else
	{
		z$int <- 1
		z$int2 <- 1
	}
	newseed <- NULL
	if (!is.null(control_algo$randomSeed))
	{
		set.seed(control_algo$randomSeed, kind="default")
		seed <- control_algo$randomSeed
	}
	else
	{
		## Draw a seed from the current random number stream, so that
		## set.seed() before siena() still gives the same results, and keep
		## it, so that the estimation can be repeated with
		## set_algorithm_saom(seed = z$seed).
		newseed <- as.integer(trunc(stats::runif(1) * 1000000))
		set.seed(newseed, kind="default")
		seed <- NULL
	}
	z$seed <- if (is.null(seed)) newseed else seed

	x$targets <- control_algo$targets
	z$x <- x
# x is designed to be readonly. Only z is returned.

	## set the global is.batch
	batchUse <- batch
	if (!batch)
	{
		if (!requireNamespace("tcltk", quietly = TRUE))
		{
				batchUse <- TRUE
				message("Package tcltk not available, forcing use of batch mode")
		}
		else
		{
			if (.Platform$OS.type != "windows")
			{
				if (!capabilities("X11"))
				{
					batchUse <- TRUE
					message("No X11 device available, forcing use of batch mode")
				}
			}
		}
		if(nzchar(Sys.getenv("RSIENA_TESTING")))
		{
			silent <- TRUE
		}
	}
	is.batch(batchUse)
	## open the output file
	Report(openfiles=TRUE, projname=control_out$projname, verbose=verbose, silent=silent)
	z <- InitReports(z, seed, newseed)

	## reset the globals for interrupts
	NullChecks()

	## create the screen
	tt <- NULL # this is set from a keyword in siena07; here the default, NULL
	if (!is.batch())
	{
		tkvars <- siena07Gui(tt=tt)
		z$tkvars <- tkvars
		z$pb <- list(pb=tkvars$pb, pbval=0, pbmax=1)
	}
	else
	{
		z$pb <- list(pb=NULL, pbval=0, pbmax=1)
	}

	## create theta values for phase 3, if necessary
	if (is.null(control_algo$thetaValues))
	{
		z$thetaValues <- NULL
		z$thetaFromFile <- FALSE
	}
	else
	{
		z$thetaValues <- control_algo$thetaValues
		z$thetaFromFile <- TRUE
	}				   	
	z <- robmon(z, x, useCluster, nbrNodes, initC, clusterString,
		clusterIter, clusterType, cl, data=data, effects=effects,
		returnDeps=returnDeps, 
		returnChains=control_out$returnChains,
		returnDataFrame=control_out$returnDataFrame,
		returnChangeContributions=control_out$returnChangeContributions, ...)
	time1 <-  proc.time()['elapsed']
	Report(c("Total computation time", round(time1 - time0, digits=2),
			"seconds.\n"), outf)
	z$compTime <- round(time1 - time0, digits=2)

	if (useCluster)
	{
		# Only stop cluster if it wasn't provided by the user
		#	  if (!length(cl))
		#		  stopCluster(z$cl)

		## need to reset the random number type to the normal one
		if (!is.null(z$oldRandomNumbers)) # not with nbrNodes as threads
		{
			assign(".Random.seed", z$oldRandomNumbers, pos=1)
		}
	}
	class(z$theta) <- "coef_siena"
	class(z) <- "sienaFit"
	attr(z, "version") <- packageDescription(pkgname, fields = "Version")
	z$tkvars <- NULL
	z$pb <- NULL
	z
}


##@onestep estimation
estimate_onestep <- function(x, fixed=x$fixed, r=1, shortenNames=FALSE)
	# use: x must be a sienaFit object;
	# fixed must be a boolean vector with length equal to the number of parameters of x,
	# or a number or vector of numbers between 0 and x$pp.
{
	if ((is.numeric(fixed)) || (is.integer(fixed)))
	{
		if (max(fixed) > x$pp)
		{
			stop(paste('The maximum requested coordinate is too high:',
					max(fixed)))
		}
		bfixed <- (1:x$pp) %in% fixed
	}
	else # it should be logical
	{
	if (length(fixed) != x$pp)
		{
			stop(paste('The length of the boolean vector is ', length(fixed),
				', but it should be ', x$pp, '.', sep=''))		
		}
		bfixed <- fixed
		fixed <- which(bfixed)
	}
	# (drop=FALSE: with one free parameter these were a number and a vector,
	# and colMeans stopped)
	dfrac <- x$dfra[!bfixed, !bfixed, drop=FALSE]
	meandev <- colMeans(x$sf[ , !bfixed, drop=FALSE])
	onestep <- x$theta
	dinv <- matrix(NA, x$pp, x$pp)
# This will keep the bfixed parameter values
	if (!all(bfixed))
	{
		if (inherits(try(dinv <- solve(dfrac), silent=TRUE), "try-error"))
		{
			warning("Generalized inverse used")
			dinv <- ginv(dfrac) # uses MASS
		}
		onestep[!bfixed] <-  x$theta[!bfixed] - r*dinv %*% meandev
	}
	names(onestep) <- x$requestedEffects$effectName
	if (shortenNames)
	{
		names(onestep) <- fromObjectToText(names(onestep))
	}
	class(onestep) <- "coef_siena"
	onestep
}

##@siena07 siena07
siena07 <- function(alg, batch = FALSE, verbose = FALSE, silent = FALSE,
	useCluster = FALSE, nbrNodes = 2,
	thetaValues = NULL,
    returnThetas = FALSE,
	thetaBound = 50,
	targets = NULL,
	initC = TRUE,
	clusterString = rep("localhost", nbrNodes), tt = NULL,
	parallelTesting = FALSE, clusterIter = !alg$maxlike,
	clusterType = c("PSOCK", "FORK"), cl = NULL, ...)
{
	exitfn <- function()
	{
		if (!is.batch())
		{
		  tcltk::tkdestroy(tkvars$tt)
		}
		## close the report file
		Report(closefiles=TRUE)
		RNGkind("default")
	}
	on.exit(exitfn())

	# If the user is passing clusters through -cl- then change the
	# useCluster to TRUE, and assign the -nbrNodes- to number of nodes
	# (also with useCluster = TRUE, where nbrNodes kept its default 2)
	if (length(cl))
	{
		useCluster <- TRUE
		nbrNodes   <- length(cl)
	}

	time0 <-  proc.time()['elapsed']
	x <- alg
	z <- NULL ## z is the object for all control information which may change.
	## x is designed to be readonly. Only z is returned.
	z$x <- x
	z$returnThetas <- returnThetas
	z$thetaBound <- thetaBound
	if (useCluster)
	{
		if (parallelTesting)
		{
			stop("cannot parallel test with multiple processes")
		}
		if (!length(cl))
		{
			clusterType <- match.arg(clusterType)
			if (.Platform$OS.type == "windows" && clusterType != "PSOCK")
			{
				stop("cannot use forking processes on Windows")
			}
		}
		# The possibility to use snow now has been dropped
		# because RSiena requires R >= 2.15.0
		# and snow is superseded.
		# if (getRversion() < "2.14.0")
		## fake this to recreate old results
		## if (TRUE)
		#{
		#	require(snow, warn.conflicts=FALSE)
		#	require(rlecuyer)
		#	clusterType <- "SOCK"
		#}
		#else
		#{
		## require(parallel)
		#}
		if (clusterIter)
		{
			z$nodeScale <- nodeScaling(nbrNodes)
			x$firstg <- x$firstg * z$nodeScale
			z$int <- nbrNodes
			z$int2 <- 1
		}
		else
		{
			z$int <- 1
			z$int2 <- nbrNodes
		}
	}
	else
	{
		z$int <- 1
		z$int2 <- 1
	}
	if (parallelTesting)
	{
		set.seed(1, kind='Wich')
		## randomseed2 is for second generator needed only for parallel testing
		randomseed2 <- .Random.seed
		## .Random.seed[2:4] <- as.integer(c(1,2,3))
		## randomseed2[2:4] <- as.integer(c(3,2,1))
		randomseed2[2:4] <- as.integer(c(1, 2, 3))
		seed <- 1
		newseed <- 1
		z$parallelTesting <- TRUE
	}
	else
	{
		randomseed2 <- NULL
		## x$randomSeed is the user seed, if any
		if (!is.null(x$randomSeed))
		{
			set.seed(x$randomSeed, kind="default")
			seed <- x$randomSeed
		}
		else
		{
			if (!nzchar(Sys.getenv("RSIENA_TESTING")))
			{
				# A seed from the user's random number stream, so that
				# set.seed() before the call makes the results reproducible
				# (the user's .Random.seed was removed here, which made R
				# start from the time and process id)
				newseed <- trunc(runif(1) * 1000000)
				set.seed(newseed)
				seed <- NULL
			}
			else
			{
				newseed <- NULL
				seed <- NULL
			}
		}
	}
	z$randomseed2 <- randomseed2
	z$seed <- if (is.null(seed)) newseed else seed

	x$targets <- targets

	## set the global is.batch
	batchUse <- batch
	if (!batch)
	{
		if (!requireNamespace("tcltk", quietly = TRUE))
		{
				batchUse <- TRUE
				message("Package tcltk not available, forcing use of batch mode")
		}
		else
		{
			if (.Platform$OS.type != "windows")
			{
				if (!capabilities("X11"))
				{
					batchUse <- TRUE
					message("No X11 device available, forcing use of batch mode")
				}
			}
		}
		if(nzchar(Sys.getenv("RSIENA_TESTING")))
		{
			silent <- TRUE
		}
	}
	is.batch(batchUse)

	## open the output file
	Report(openfiles=TRUE, projname=x$projname, verbose=verbose, silent=silent)
	z <- InitReports(z, seed, newseed)

	## reset the globals for interrupts
	NullChecks()

	## create the screen
	if (!is.batch())
	{
		tkvars <- siena07Gui(tt=tt)
		z$tkvars <- tkvars
		z$pb <- list(pb=tkvars$pb, pbval=0, pbmax=1)
	}
	else
	{
		z$pb <- list(pb=NULL, pbval=0, pbmax=1)
	}

	## create theta values for phase 3, if necessary
	if (is.null(thetaValues))
	{
		z$thetaValues <- NULL
		z$thetaFromFile <- FALSE
	}
	else
	{
		if (!x$simOnly)
		{
			stop("Inconsistent combination simOnly - thetaValues: ",
				"thetaValues was given, but simOnly was not specified in ",
				"the algorithm object.", call. = FALSE)
		}
		if (!is.matrix(thetaValues))
		{
			stop('thetaValues should be a matrix.')
		}
		z$thetaValues <- thetaValues
		z$thetaFromFile <- TRUE
	}

	z <- robmon(z, x, useCluster, nbrNodes, initC, clusterString,
		clusterIter, clusterType, cl, ...)

	time1 <-  proc.time()['elapsed']
	Report(c("Total computation time", round(time1 - time0, digits=2),
			"seconds.\n"), outf)
	z$compTime <- round(time1 - time0, digits=2)

	if (useCluster)
	{
		# Only stop cluster if it wasn't provided by the user
		#	  if (!length(cl))
		#		  stopCluster(z$cl)

		## need to reset the random number type to the normal one
		if (!is.null(z$oldRandomNumbers)) # not with nbrNodes as threads
		{
			assign(".Random.seed", z$oldRandomNumbers, pos=1)
		}
	}

	class(z) <- "sienaFit"
	attr(z, "version") <- packageDescription(pkgname, fields = "Version")
	z$tkvars <- NULL
	z$pb <- NULL
	z
}

##@InitReports siena07 Print report
InitReports <- function(z, seed, newseed)
{
	Report("\n\n-----------------------------------\n", outf)
	Report("New Analysis started.\n", outf)
	Report(c("Date and time:", format(Sys.time(),"%d/%m/%Y %H:%M:%S")), outf)
	Report("\nNew results follow.\n", outf)
	Report("-----------------------------------\n", outf)
	version <- packageDescription(pkgname, fields = "Version")
	Report(c(paste("\n", pkgname, " version ", sep = ""), version, " (",
		format(as.Date(packageDescription(pkgname, fields = "Date")), "%d %b %y"),
		")", "\n\n"), sep = "", outf)
	if (z$x$simOnly)
	{
		Heading(1, outf, "Simulations.")
	}
	else
	{
		Heading(1, outf, "Estimation by stochastic approximation algorithm.")
	}
	if (is.null(seed))
	{
		Report("Random initialization of random number stream.\n", outf)
		if (!is.null(newseed))
		{
			Report(sprintf("Current random number seed is %d.\n", newseed), outf)
		}
	}
	else
	{
		Report(sprintf("Current random number seed is %d.\n", seed), outf)
	}
	z$version <- version
	z$startingDate <- date()
	z
}

##@AnnouncePhase siena07 Progress reporting
AnnouncePhase <- function(z, x, subphase=NULL)
{
	## require(tcltk)
	if (!is.batch())
	{
		tcltk::tkdelete(z$tkvars$phase, 0, "end")
		tcltk::tkinsert(z$tkvars$phase, 0, paste(" ", z$Phase))
		tcltk::tkdelete(z$tkvars$subphase, 0, "end")
		tcltk::tkdelete(z$tkvars$iteration, 0, "end")
		tcltk::tkinsert(z$tkvars$iteration, 0, format(0, width=6))
	}
	if (missing(subphase))
	{
		if (is.batch())
		{
			##Report(c("\nStart phase", z$Phase, "\n"), cf)
			Report(c("\nStart phase", z$Phase, "\n"))
		}
	}
	else
	{
		if (!is.batch())
		{
			tcltk::tkinsert(z$tkvars$subphase, 0, paste(" ", subphase))
		}
		else
		{
			##Report(c("\nStart phase ", z$Phase, ".", subphase, "\n"),
			##sep="", cf)
			Report(c("\nStart phase ", z$Phase, ".", subphase, "\n"), sep="")
		}
	}
	if (z$Phase == 0)
	{
		if (!is.batch())
		{
			## at most 30 lines visible; the rest is reached by scrolling
			labels <- EffectLabels(z)
			for (w in z$tkvars[c("names", "current", "deviations", "quasi")])
			{
				tcltk::tkconfigure(w, height=min(z$pp, 30))
			}
			tcltk::tkconfigure(z$tkvars$names,
				width=min(60, max(20, nchar(labels))))
			tcltk::tkdelete(z$tkvars$names, "1.0", "end")
			tcltk::tkinsert(z$tkvars$names, "1.0",
				paste0(labels, "\n", collapse=""))
		}
		n1pos <- z$n1 * (z$pp + 1)
		z$n2min0 <- 7 + z$pp
		z$n2min0 <- max(5, z$n2min0 /
			(if (is.null(z$nodeScale)) z$int else z$nodeScale))
		z$n2minimum<- rep(0, x$nsub)
		z$n2maximum<- rep(0, x$nsub)
		## 2.5198421 = 2^(4/3); this gives a gain parameter of order n^(-3/4) ##
		if (x$nsub > 0)
		{
			z$n2minimum[1] <-
				ifelse(is.null(x$n2start), trunc(z$n2min0 * 2.52), x$n2start)
			## the 200 extra iterations allowed are scaled as the lengths
			n2extra <- round(200 /
				(if (is.null(z$nodeScale)) 1 else z$nodeScale))
			z$n2maximum[1] <- z$n2minimum[1] + n2extra
			if (x$nsub > 1)
			{
				for (i in 2:x$nsub)
				{
					z$n2minimum[i] <- trunc(z$n2minimum[i-1] * 2.52)
					z$n2maximum[i] <- z$n2minimum[i] + n2extra
				}
			}
		}
		z$n2partsum <- c(0, cumsum(z$n2maximum))
		n2sum <- sum(z$n2maximum)
		##Progress bar
		pbmax <- n1pos + n2sum + x$n3
		z$n1pos<- n1pos
		if (!x$maxlike && z$FinDiff.method)
			pbmax <- pbmax + x$n3 * z$pp
		z$pb$pbval <- 0
		z$pb <- createProgressBar(z$pb, maxvalue=pbmax)
		z$pb$pbmax <- pbmax
	}
	if (z$Phase==2)
	{
		propo <- z$n1pos + z$n2partsum[max(subphase,1)]
		if (propo> getProgressBar(z$pb))
			z$pb <-setProgressBar(z$pb,propo)
	}
	if (z$Phase ==3)
	{
		propo <- z$n1pos + z$n2partsum[x$nsub + 1]
		if (!z$AllUserFixed)
			z$pb <- setProgressBar(z$pb,propo)
		else
		{
			max_progress <- x$n3
			z$pb <-createProgressBar(z$pb,max_progress)
		}
	}
	z
}
##@roundfreq siena07 Prettify interval between progress reports
roundfreq <- function(w)
{
	vec1 <- c(1, 2, 3, 4, 31, 66, 101, 300, 500)
	vec2 <- c(1, 2, 3, 20, 50, 100, 200, 500)
	if (is.batch())
		w <- max(10,vec2[findInterval(w, vec1, all.inside=TRUE)])
	else
		w <- vec2[findInterval(w, vec1[1:7], all.inside=TRUE)]
	w
}

##@WriteOutTheta siena07 Progress reporting
WriteOutTheta <- function(z)
{
	if (!is.batch())
	{
		DisplayTheta(z)
	}
	else
	{
		Report(c("theta:", format(z$theta, digits=3), "\n"))
	}
	Report("Current parameter values:\n", cf)
	Report(format(z$theta), cf, fill=80)
}

##@DisplayThetaAutocor siena07 Progress reporting
DisplayThetaAutocor <- function(z)
{
	if (!is.batch())
	{
		DisplayTheta(z)
		tcltk::tkdelete(z$tkvars$quasi, "1.0", "end")
		tcltk::tkinsert(z$tkvars$quasi, "1.0", FormatString(z$pp, z$ac))
	}
	else
	{
		Report(c("theta", format(z$theta, digits=3),"\n"))
		Report(c("ac", format(z$ac, digits=3), "\n"))
	}

}
##@DisplayandWriteTheta siena07 Progress reporting
DisplayandWritetheta <- function(z)
{
	if (!is.batch())
	{
		DisplayTheta(z)
	}
	else
	{
		Report(c("theta", format(z$theta, digits=3), "\n"))
	}
}
##@DisplayTheta siena07 Progress reporting
DisplayTheta <- function(z)
{
	if (!is.batch())
	{
		tcltk::tkdelete(z$tkvars$current, "1.0", "end")
		tcltk::tkinsert(z$tkvars$current, "1.0", FormatString(z$pp, z$theta))
	}

}
##@EffectLabels siena07 Progress reporting
## One line per parameter: number, dependent variable, shortName and the
## interaction1 and interaction2 fields that are not empty; for rate
## parameters also the period. For user-defined interactions (unspInt etc.)
## the effects that are combined, as "egoX alc x transTrip".
## A character vector, one element per line.
EffectLabels <- function(z)
{
	nbrs <- format(seq_len(z$pp))
	eff <- z$requestedEffects
	if (is.null(eff) || nrow(eff) != z$pp)
	{
		return(paste0(nbrs, "."))
	}
	## shortName with the interaction fields that are not empty
	describe <- function(e)
	{
		out <- as.character(e$shortName)
		for (v in c("interaction1", "interaction2"))
		{
			iv <- as.character(e[[v]])
			if (length(iv) == length(out))
			{
				iv[is.na(iv)] <- ""
				out <- ifelse(iv != "", paste(out, iv), out)
			}
		}
		out
	}
	labels <- describe(eff)
	all_effects <- if (is.null(z$effects)) eff else z$effects
	inter <- which(eff$shortName %in% c("unspInt", "behUnspInt", "contUnspInt"))
	for (i in inter)
	{
		parts <- character(0)
		for (v in c("effect1", "effect2", "effect3"))
		{
			k <- match(eff[[v]][i], all_effects$effectNumber)
			if (!is.na(k) && eff[[v]][i] != 0)
			{
				parts <- c(parts, describe(all_effects[k, ]))
			}
		}
		if (length(parts) > 1)
		{
			labels[i] <- paste(parts, collapse = " x ")
		}
	}
	labels <- paste0(eff$name, ": ", labels)
	if (!is.null(eff$period) && !is.null(eff$basicRate))
	{
		rate <- eff$basicRate & !is.na(eff$period)
		labels[rate] <- paste0(labels[rate], " (period ", eff$period[rate], ")")
	}
	paste0(nbrs, ". ", labels)
}
##@FormatString siena07 Progress Reporting
FormatString <- function(pp, value)
{
	ppuse <- pp
	nbrs <- format(1:ppuse)
	nch <- nchar(nbrs[1])
#	formatstr <- paste("%", nch, "d.%", (13 - nch), ".4f\n", sep="",
#		collapse="")
#	paste(sprintf(formatstr, 1:ppuse, value[1:ppuse]), collapse="")
# In version 1.4.13 changed to:
	formatstr1 <- paste("%", nch, "d.%", (13 - nch), ".4f\n", sep="",
		collapse="")
	formatstr2 <- paste("%", nch, "d.%", (13 - nch), ".4g\n", sep="",
		collapse="")
	formatstr <- ifelse(abs(value[1:ppuse]) >= 1e5, formatstr2, formatstr1)
	formatstr[is.na(formatstr)] <- formatstr1 
	paste(sprintf(formatstr, 1:ppuse, value[1:ppuse]), collapse="")	
}
##@DisplayDeviations siena07 Progress reporting
DisplayDeviations <- function(z, fra)
{
	if (!is.batch())
	{
		tcltk::tkdelete(z$tkvars$deviations, "1.0", "end")
		tcltk::tkinsert(z$tkvars$deviations, "1.0", FormatString(z$pp, fra))
	}
}
##@DisplayIteration siena07 Progress reporting
DisplayIteration <- function(z)
{
	if (!is.batch())
	{
		tcltk::tkdelete(z$tkvars$iteration, 0, "end")
		tcltk::tkinsert(z$tkvars$iteration, 0, format(z$nit, width=6))
		tcltk::tcl("update")
	}
}
##@Root siena07 Safe square root for compatibility with siena3. Probably not necessary in R.
Root<- function(x)
{
	ifelse(abs(x) > 1e-36, sqrt(abs(x)), 1e-18)
}

##@getProgressBar siena07 Progress reporting
getProgressBar <- function(pb)
{
	if (is.batch())
		val <- pb$pbval
	else
		val <- as.numeric(tcltk::tclvalue(tcltk::tkcget(pb$pb, "-value")))
	val
}

##@setProgressBarProgress siena07 reporting
setProgressBar <- function(pb, val)
{
	if (is.batch())
	{
		pb$pbval <- val
	}
	else
	{
		tcltk::tkconfigure(pb$pb, value=val)
		tcltk::tcl("update")
	}
	pb
}
##@createProgressBar siena07 Progress reporting
createProgressBar <- function(pb, maxvalue)
{
	if (is.batch())
		pb$pbmax <- maxvalue
	else
		tcltk::tkconfigure(pb$pb, maximum=maxvalue)
	pb
}
##@tkErrorMessage Miscellaneous Not used
tkErrorMessage <- function()
{
	tcltk::tkmessageBox(geterrmessage(), icon="error")
}

##@errorHandler Miscellaneous Not used
errorHandler <- function()
{
	## opts <- options()
	if (!is.batch())
	{
		options(show.error.messages=FALSE)
		options(error=tkErrorMessage)
	}
}

##@coef.sienaFit method for sienaFit
coef.sienaFit <- function(object, dropRates=TRUE, shortenNames=FALSE, ...)
{
	result <- object$theta
	if (shortenNames)
	{
		names(result) <- fromObjectToText(object$requestedEffects$effectName)
	}
	else
	{
		names(result) <- object$requestedEffects$effectName
	}	
	if (dropRates)
	{
		result <- result[!object$requestedEffects$basicRate]
	}
	class(result) <- "coef_siena"
	result
}


coefficients <- function(object, ...) UseMethod("coefficients", object)

coefficients.sienaFit <- function(object,  dropRates=TRUE, shortenNames=FALSE, ...)
{   
	coef(object, dropRates, shortenNames, ...)
}


##@vcov.sienaFit method for sienaFit
vcov.sienaFit <- function(object, dropRates=TRUE, shortenNames=FALSE, ...)
{
	result <- object$covtheta
	if (shortenNames)
	{
		colnames(result) <- fromObjectToText(object$requestedEffects$effectName)
	}
	else
	{
		colnames(result) <- object$requestedEffects$effectName
	}	
	rownames(result) <- colnames(result)
	if (dropRates)
	{
		return(result[!object$requestedEffects$basicRate,!object$requestedEffects$basicRate])
	}
	else
	{
		return(result)
	}
}

##@print.coef_siena Methods
print.coef_siena <- function(x, digits=4, ...)
{
	print(round(matrix(x,dimnames=list(names(x), "coef ")), digits))
	invisible(x)
}

fromObjectToText <- function(a, type='notex'){
# This is an extended version of the function in sienatable.r
	b <- as.character(a)
	if (type == 'tex')
	{
		b <- gsub('->', '$\\rightarrow$', fixed=TRUE, b)
		b <- gsub('<-', '$\\leftarrow$', fixed=TRUE, b)
		b <- gsub('<>', '$\\leftrightarrow$', fixed=TRUE, b)
		b <- gsub('=>', '$\\Rightarrow$', fixed=TRUE, b)
		b <- gsub('>=', '$\\geq$', fixed=TRUE, b)
		b <- gsub('<=', '$\\leq$', fixed=TRUE, b)
		b <- gsub('sqrt', '$\\sqrt{}$', fixed=TRUE, b)
		b <- gsub('&', '.', fixed=TRUE, b)
	}
# Note: R changes \\ to \ but still displays \\ in printing the string.
	b <- gsub(" (density)", "", fixed=TRUE, b)
	b <- gsub("ocity", "", fixed=TRUE, b)
	b <- gsub("itive", "", fixed=TRUE, b)
	b <- gsub("iated", "", fixed=TRUE, b)
	b <- gsub("basic ", "", fixed=TRUE, b)
	b <- gsub("rate constant ", "", fixed=TRUE, b)
	b <- gsub("(period ", "(per_", fixed=TRUE, b)
	b <- gsub("degree", "deg", fixed=TRUE, b)
	b <- gsub("arity", "", fixed=TRUE, b)
	b <- gsub("ativity", "", fixed=TRUE, b)
	b <- gsub("ivity", "", fixed=TRUE, b)
	b <- gsub("erence", "", fixed=TRUE, b)
	b <- gsub("tot.", "tot", fixed=TRUE, b)
	b <- gsub("av.", "av", fixed=TRUE, b)
	b <- gsub("aver.", "av", fixed=TRUE, b)
	b <- gsub(" at ", " ", fixed=TRUE, b)
	b <- gsub(" of ", " ", fixed=TRUE, b)
	b <- gsub(" by ", " ", fixed=TRUE, b)
	b <- gsub("compression", "compr", fixed=TRUE, b)
	b <- gsub("triplets", "tripl", fixed=TRUE, b)
	b <- gsub("weighted", "wght", fixed=TRUE, b)
	b <- gsub("weight", "wght", fixed=TRUE, b)
	b <- gsub("maximum", "max", fixed=TRUE, b)
	b <- gsub("minimum", "min", fixed=TRUE, b)
	b <- gsub(" -> ", ">", fixed=TRUE, b)
	b <- gsub(" <- ", "<", fixed=TRUE, b)
	b <- gsub(" <> ", "=", fixed=TRUE, b)
	b <- gsub(" - ", "-", fixed=TRUE, b)
	b <- gsub(" * ", "*", fixed=TRUE, b)
	b <- gsub(" x ", "*", fixed=TRUE, b)
	b <- gsub("ilarity", "", fixed=TRUE, b)
	b <- gsub('^(1/1)', '(1)', fixed=TRUE, b)
	b <- gsub('^(1/2)', '(sqrt)', fixed=TRUE, b)
	b <- gsub(' (', '(', fixed=TRUE, b)
	b <- gsub('^', '', fixed=TRUE, b)
	b <- gsub('_', '-', fixed=TRUE, b)
	b <- gsub('#', '.', fixed=TRUE, b)	
	if (type != 'tex')
	{
		b <- gsub(' ', '_', fixed=TRUE, b)
		b <- gsub('.', '_', fixed=TRUE, b)
		b <- gsub('__', '_', fixed=TRUE, b)
		b <- gsub('_(', '(', fixed=TRUE, b)
	}
	b
}

##@nodeScaling siena07 Phase 2 with nbrNodes simulations per step
## With nbrNodes >= 2 (cluster or threads) every phase 2 step averages the
## deviations of nbrNodes simulations, which reduces the noise of the step,
## but not the deterministic progress, which goes with gain * iterations.
## Up to RSiena 1.5 the initial gain was multiplied by sqrt(nbrNodes) and the
## minimum subphase lengths divided by nbrNodes; with 16 nodes that did not
## converge (tconv.max 0.8-1.8 for the s50 model of dev/verify/nodes_many.R:
## gain 0.8 is too large). Now the gain is multiplied by
## g = min(sqrt(nbrNodes), 2) and the minimum subphase lengths and the 200
## extra iterations allowed are divided by g: gain * iterations stays as for
## one simulation per step, and the noise per step is not larger
## (g^2 / nbrNodes <= 1). Returns g (stored as z$nodeScale).
nodeScaling <- function(nbrNodes)
{
	min(sqrt(nbrNodes), 2)
}
