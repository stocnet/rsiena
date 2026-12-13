##/*****************************************************************************
## * SIENA: Simulation Investigation for Empirical Network Analysis
## *
## * Web: https://www.stats.ox.ac.uk/~snijders/siena
## *
## * File: effectsMethods.r
## *
## * Description: This file contains the print and edit methods for the
## * class sienaEffects
## *
## ****************************************************************************/

set_effect <- function(x, ...) UseMethod("set_effect", x)

##@set_effect.sienaEffects Methods new names
# points to setEffect and includeEffects
set_effect.sienaEffects <- function(x, shortNames, type="eval",
			depvar=x$name[1], covar1="", covar2="",
			effect1=0, effect2=0, effect3=0, period=1, group=1, 
			parameter=NULL, initialValue = 0, random=FALSE,
			timeDummy = ",", 
			include=TRUE, fix=FALSE, test=FALSE, verbose=TRUE, ...)
{
	if (!hasArg(shortNames))
	{
		stop("Function set_effect needs one or more shortNames")
	}
# Test whether the shortNames are given as characters that are not objects:
	suppressWarnings(notObjects <- inherits(try(shortNames[[1]], silent=TRUE), 
										"try-error"), classes = "warning")
	if (notObjects)
	{
		if (length(substitute(shortNames))==1)
		{
			shn1 <- substitute(shortNames)
		}
		else
		{
			shn1 <- substitute(shortNames)[-1]
		}
		shn2 <- sapply(shn1, function(x) deparse(x))	
	}
	else
	{
		if (length(shortNames)==1)
		{
			shn2 <- shortNames
		}
# else test whether the shortNames are {names of objects} or {character strings}:
# (of course those objects also must be character strings)
		else if (is.symbol(substitute(shortNames)[[2]])) # names of objects
		{
			shn2 <- unlist(shortNames)
		}
		else # character strings
		{
			shn1 <- substitute(shortNames)[-1]
			shn2 <- sapply(shn1, function(x) x)	
		}
	}
	if (length(shn2) == 0)
	{
		stop("Some shortNames are needed")
	}
	else if (length(shn2) == 1)
	{
		setEffect(x, shn2, parameter = parameter,
			fix=fix, test=test, random=random, initialValue = initialValue,
			timeDummy = timeDummy, include = include,
			name = depvar, type = type, 
			interaction1 = covar1, interaction2 = covar2, 
			effect1=effect1, effect2=effect2, effect3=effect3,
			period=period, group=group, 
			character=(is.character(shn2)), verbose = verbose)
	}
	else
	{
		if (hasArg(parameter))
		{
			warning("For more than one shortName, function set_effect does not consider parameters")
		}		
		includeEffects(x, shn2, include = include, name = depvar, type = type,
			interaction1 = covar1, interaction2 = covar2, 
			fix=fix, test=test, character=TRUE,
			verbose = verbose)
	}
}


set_interaction <- function(x, ...) UseMethod("set_interaction", x)

##@set_interaction.sienaEffects Methods new names
set_interaction.sienaEffects <- function(x, shortNames, type="eval",
			depvar=x$name[1], covar1=rep("", 3), covar2=rep("", 3), 
			initialValue = 0, random=FALSE,
			include=TRUE, fix=FALSE, test=FALSE, verbose=TRUE, ...)
{
# Same beginning as set_effect;
# I (TS) did not succeed in making this part into a common function.
	stop23 <- "shortNames should be a list of 2 or 3 shortNames"
	if (!hasArg(shortNames))
	{
		stop("Function set_interaction needs a list of two or three shortNames")
	}
# Test whether the shortNames are given as characters that are not objects:
	suppressWarnings(notObjects <- inherits(try(shortNames[[1]], silent=TRUE), 
										"try-error"), classes = "warning")
	if (notObjects)
	{
		if (length(substitute(shortNames))==1)
		{
			shn1 <- substitute(shortNames)
			stop(stop23)
		}
		else
		{
			shn1 <- substitute(shortNames)[-1]
		}
		shn2 <- sapply(shn1, function(x) deparse(x))	
	}
	else
	{
		if (length(shortNames)==1)
		{
			shn2 <- shortNames
			if (length(shn2) <= 1)
			{
				stop(stop23)
			}
		}
# else test whether the shortNames are {names of objects} or {character strings}:
# (of course those objects also must be character strings)
		else if (is.symbol(substitute(shortNames)[[2]])) # names of objects
		{
			shn2 <- unlist(shortNames)
			if (length(shn2) <= 1)
			{
				stop(stop23)
			}
		}
		else # character strings
		{
			shn1 <- substitute(shortNames)[-1]
			shn2 <- sapply(shn1, function(x) x)	
		}
	}
	if (hasArg("parameter"))
	{
		warning("Function set_interaction does not consider parameters")
	}		
	includeInteraction(x, shn2, include = include, name = depvar,
    type = type, interaction1 = covar1, interaction2 =covar2,
    fix=fix, test=test, random=random, initialValue=initialValue,
    character = TRUE, verbose = verbose)
}

##@print.sienaEffects Methods
print.sienaEffects <- function(x, fileName=NULL, includeOnly=TRUE, 
    expandDummies=FALSE, includeRandoms=FALSE, dropRates=FALSE, includeShortNames=FALSE, ...)
{
    if (!inherits(x, "sienaEffects"))
        stop("not a legitimate Siena effects object")

    # a selection of columns keeps the class but cannot be printed as below
    needed <- c("name", "effectName", "shortName", "include", "fix", "test",
        "initialValue", "parm", "type", "timeDummy", "basicRate", "effect1",
        "effect2", "effect3")
    if (!all(needed %in% names(x)))
    {
        print.data.frame(x, ...)
        return(invisible(x))
    }
    if (typeof(fileName)=="character")
    {
        sink(fileName, split=TRUE)
        on.exit(sink()) # also after an error
    }

    if (expandDummies)
    {
        if(includeOnly && !all(x[x$include, "timeDummy"] == ",")
            || !all(x[, "timeDummy"] == "," ))
        {
            x <- sienaTimeFix(x)$effects
        }
    }
    if (nrow(x) > 0)
    {
        nDependents <- length(unique(x$name))
        userSpecifieds <- x$shortName[x$include] %in%
            c("unspInt", "behUnspInt", "contUnspInt")
        endowments <- !x$type[x$include] %in% c("rate", "eval", "gmm")
        # includes creations and gmm
        gmm <- any(x$type[x$include] %in% "gmm")
        timeDummies <- !x$timeDummy[x$include] == ","
		if (includeShortNames)
		{
			specs <- as.data.frame(x[, c("effectNumber", "name", "effectName", 
				"shortName", "include", "fix",
                "test", "initialValue", "parm")])	
		}
		else
		{
			specs <- as.data.frame(x[, c("name", "effectName", "include", "fix",
                "test", "initialValue", "parm")])
		}
        if (includeOnly)
        {
            included <- x$include
        }
        else
        {
            included <- rep(TRUE, nrow(x))
        }
        if (dropRates)
        {
            included <- included & !x$basicRate
        }
        specs <- specs[included, ]
        if (nrow(specs) > 0)
        {
            row.names(specs) <- seq_len(nrow(specs))
        }
        if (nDependents == 1)
        {
			whichname <- which(names(specs)=="name")
            specs <- specs[, -whichname]  # drop name of dependent variable
        }
        # (with both, the column type was added twice)
        if (any(endowments) || gmm)
        {
            specs <- cbind(specs, type=x[included, "type"])
        }
        if (any(timeDummies))
        {
            specs <- cbind(specs, timeDummy=x[included, "timeDummy"])
        }
        if (any(userSpecifieds))
        {
            specs <- cbind(specs, x[included, c("effect1", "effect2")])
            if (any (x$effect3[included] > 0))
            {
                specs <- cbind(specs, effect3=x[included, "effect3"])
            }
        }
        if (includeRandoms)
        {
            specs <- cbind(specs, randomEffects=x[included, "randomEffects"])
        }
        specs[, "initialValue"] <- format(round(specs$initialValue,digits=5),
            width=10)
        if (nrow(specs) > 0)
        {
          if (gmm)
              {
                cat('\n Effects and statistics for estimation by the Generalized Method of Moments\n')
                specs1 <- specs[specs$type!='gmm',]
                if (nrow(specs1) > 0)
                {
                  cat('\n Effects\n')
                  row.names(specs1) <- seq_len(nrow(specs1))
                  print(as.matrix(specs1), quote=FALSE)
                }
                if (any(specs$type=='gmm'))
                {
                  cat('\n Regular and GMoM statistics\n')
                  specs2 <- specs[specs$type=='gmm',]
                  specs3 <- rbind(specs1, specs2)
                  specs3$Statistic <- c(rep("Regular",nrow(specs1)),
                                        rep("GMoM",nrow(specs2)))
                  row.names(specs3) <- seq_len(nrow(specs3))
                  # by name: column 9 was right only for some column sets
                  # (one dependent variable: "undefined columns selected")
                  shown <- c(intersect(c("name", "effectName"), names(specs3)),
                      "Statistic")
                  print(as.matrix(specs3[, shown]), quote=FALSE)
                }
              }
            else
            {
                print(as.matrix(specs), quote=FALSE)
            }
        }
        else
        {
            print.data.frame(specs)
        }
    }
    else
    {
        print.data.frame(x)
    }
    if (includeRandoms)
    {
        nfeff <- sum((!x$randomEffects) & x$include & (!x$fix) & (!x$basicRate))
        nreff <- sum(x$randomEffects & x$include & (!x$fix) & (!x$basicRate))
        # the rates of the group with the most periods (as in multi_siena;
        # before, those of group 2, wrong if the numbers of periods differ)
        nrate <- max(tapply(x$basicRate & x$include & (!x$fix), x$group, sum))
        if (sum(x$group != 1) > 0) # else there is only one group, and counting should be different.
        {
            cat('Length of priorSigEta for sienaBayes, if used, should be',
                nfeff, '.\n')
            cat('Dimensions of priorMu and priorSigma for sienaBayes should be',
                nreff, '+', nrate, '=', nreff+nrate,'.\n')
        }
        else if (dim(x)[1] > 1)
        # to avoid the following if called from includeInteraction or setEffect
        {
            cat('There are', nreff, 'random effects.\n')
        }
    }
    invisible(x)
}

##@summary.sienaEffects Methods
summary.sienaEffects <- function(object, includeOnly=TRUE,
    expandDummies=FALSE, ...)
{
    if (!inherits(object, "sienaEffects"))
        stop("not a legitimate Siena effects object")
    if (expandDummies && (includeOnly && !all(object[object$include,
                "timeDummy"] == ",")
            || !all(object[, "timeDummy"] == ",")))
    {
        object <- sienaTimeFix(object)$effects
    }
    if (includeOnly)
    {
        object <- object[object$include, ]
    }
    class(object) <- c("summary.sienaEffects", class(object))
    object
}

##@print.summary.sienaEffects Methods
print.summary.sienaEffects <- function(x, fileName=NULL, ...)
{
    if (!inherits(x, "summary.sienaEffects"))
        stop("not a legitimate summary of a Siena effects object")
    ## find out if any columns need removing because they will not print

    problem <- sapply(x, function(x) {
        inherits(try(unlist(x[[1]]), silent=TRUE), "try-error")
    })
    if (any(problem))
    {
        x1 <- x[, problem]
        x <- x[, !problem]
    }
    if (typeof(fileName)=="character")
    {
        sink(fileName, split=TRUE)
        on.exit(sink()) # also after an error
    }
    print.data.frame(x)
    if (any(problem))
    {
        lapply(x1, print)
    }
    invisible(x)
}

edit.sienaEffects <- function(name, ...)
{
    if (!interactive())
    {
        return(name)
    }
    ## store the original column order
    originalNames <- names(name)
    ## move function name and other things out of the way
    priorityColumns <- c("name", "effectName", "type", "include", "fix",
        "test", "initialValue", "parm", "shortName")
    priorityX <- name[, priorityColumns]
    notPriorityX <- name[, -c(match(priorityColumns, names(name)))]
    name <- cbind(priorityX, notPriorityX)

    ## get edit.data.frame to do the actual edit
    tmp <- NextMethod(, , edit.row.names=FALSE)

    ## re-sort the columns
    tmp <- tmp[, match(originalNames, names(tmp))]
    class(tmp) <- c("sienaEffects", class(tmp))
	 attr(tmp, "version") <- packageDescription(pkgname, fields = "Version")
    tmp
}

##@updateSpecification Methods add specified effects from other effects object
updateSpecification <- function(effects.to, effects.from,
									effects.extra=NULL, name.to=NULL, name.from=NULL)
{
    if (!inherits(effects.to, "sienaEffects"))
    {
        stop("effects.to is not an effects object")
    }
    if (!inherits(effects.from, "sienaEffects"))
    {
        stop("effects.from is not an effects object")
    }
    if (is.null(name.from))
    {
        prevEffects <-
            effects.from[which((effects.from$type != 'gmm')&((effects.from$include))),]
    }
    else
    {
        if (!is.character(name.from))
        {
            stop("name.from should be a string")
        }
        prevEffects <-
            effects.from[which((effects.from$type != 'gmm')&((effects.from$include))&
                (effects.from$name == name.from)),]
    }
    oldlist <- apply(prevEffects, 1, function(x)
                     paste(x[c("name", "shortName",
                               "type", "groupName",
                               "interaction1", "interaction2",
                               "period", "effect1", "effect2", "effect3")],
                           collapse="|"))
    efflist <- apply(effects.to, 1, function(x)
                     paste(x[c("name", "shortName",
                               "type", "groupName",
                               "interaction1", "interaction2",
                               "period", "effect1", "effect2", "effect3")],
                            collapse="|"))
    if (!(is.null(name.to)))
    {
        if (!is.character(name.to))
        {
            stop("name.to should be a string")
        }
        else if (name.to == "all") # omit matching on "name"
        {
            oldlist <- apply(prevEffects, 1, function(x)
                     paste(x[c("shortName",
                               "type", "groupName",
                               "interaction1", "interaction2",
                               "period", "effect1", "effect2", "effect3")],
                           collapse="|"))
            efflist <- apply(effects.to, 1, function(x)
                     paste(x[c("shortName",
                               "type", "groupName",
                               "interaction1", "interaction2",
                               "period", "effect1", "effect2", "effect3")],
                            collapse="|"))
        }
    }
    use <- (efflist %in% oldlist)
    correspondence <- match(efflist, oldlist)
    if (!(is.null(name.to)))
    {
        if (name.to != "all")
        {
            use <- (use & (effects.to$name == name.to))
        }
    }
    effects.to$include[use] <- TRUE
    effects.to$fix[use] <- prevEffects$fix[correspondence][use]
    effects.to$test[use] <- prevEffects$test[correspondence][use]
    effects.to$parm[use] <- prevEffects$parm[correspondence][use]
    effects.to$randomEffects[use] <- prevEffects$randomEffects[correspondence][use]
    effects.to$initialValue[use] <- prevEffects$initialValue[correspondence][use]
# the above does not transfer interaction effects.
# A lot of work is needed to get the information about the interacting effects.
    inter <- which(prevEffects$include &
						(prevEffects$shortName %in% c("unspInt","behUnspInt","contUnspInt")))
    if (length(inter) >= 1)
	{
	# look up the interacting main effects, and try to get information
	# about which are the interacting effects.
	    sienaMessage("Handling interactions ... ")
		efn1 <- prevEffects$effect1[inter]
		efn2 <- prevEffects$effect2[inter]
		efn3 <- prevEffects$effect3[inter]
	# prepare a stopmessage; this will possibly be used at various places.
		if (is.null(effects.extra))
		{
			stopMessage <- paste("Effects object ", deparse(substitute(effects.from)),
					" contains some interactions \n",
					" but there is no information ",
					"for the corresponding main effects.", sep="")
		}
		else
		{
			stopMessage <- paste("Effects object ", deparse(substitute(effects.from)),
					" contains some interactions \n",
					"  and neither this nor ", deparse(substitute(effects.extra)),
					"\n contains information for the corresponding main effects.", sep="")
		}
	# Note that some of efn3 may be 0,
	# and effects.from$effectNumber starts counting from 1.
	# First try to find the corresponding main effects in effects.from
		three <- (efn3 > 0)
		mefn1 <- match(efn1, effects.from$effectNumber)
		mefn2 <- match(efn2, effects.from$effectNumber)
		mefn3 <- ifelse(three, match(efn3, effects.from$effectNumber), 0)
		effects.fr <- effects.from
		if (any(is.na(c(mefn1,mefn2,mefn3))))
		{
			if (is.null(effects.extra))
			{
				stop("Effects object ", deparse(substitute(effects.from)),
					" contains some interactions \n",
					"  without information for the corresponding main effects,\n",
					"  and there is no effects.extra.")
			}
			else
			{
				if (!inherits(effects.extra, "sienaEffects"))
				{
					stop("effects.extra is needed, and is not an effects object")
				}
	# Now try to find the corresponding main effects in effects.extra
				version1 <- attr(effects.from, "version")
				version2 <- attr(effects.extra, "version")
				sameversion <- FALSE
				if ((!is.null(version1)) & (!is.null(version2)))
				{
					sameversion <- (version1==version2)
				}
				if (!sameversion)
				{
					warning("RSiena versions of effects.from and effects.extra",
						" are different;\n",
						"  check that the effects object",
						" generated by updateSpecification is correct.")
				}
				mefn1 <- match(efn1, effects.extra$effectNumber)
				mefn2 <- match(efn2, effects.extra$effectNumber)
				mefn3 <- ifelse(three, match(efn3, effects.extra$effectNumber), 0)
				if (any(is.na(c(mefn1,mefn2,mefn3))))
				{
					stop(stopMessage)
				}
				effects.fr <- effects.extra
			}
		}
        shn1  <- effects.fr[mefn1,"shortName"]
        shn2  <- effects.fr[mefn2,"shortName"]
		shn3  <- rep('', length(three))
        shn3[three]  <- effects.fr[mefn3[three],"shortName"]
        int11  <- effects.fr[mefn1,"interaction1"]
        int12  <- effects.fr[mefn2,"interaction1"]
		int13  <- rep('', length(three))
        int13[three]  <- effects.fr[mefn3[three],"interaction1"]
        int21  <- effects.fr[mefn1,"interaction2"]
        int22  <- effects.fr[mefn2,"interaction2"]
		int23  <- rep('', length(three))
        int23[three]  <- effects.fr[mefn3[three],"interaction2"]
        nam  <- prevEffects[inter,"name"]
        typ   <- prevEffects[inter,"type"]
        fixx  <- prevEffects[inter,"fix"]
        tests <- prevEffects[inter,"test"]
        rand  <- prevEffects[inter,"randomEffects"]
		initv <- prevEffects[inter,"initialValue"]
#browser()
        for (k in seq_along(inter)){
			sienaMessage(k," ")
			flush.console()
			if (three[k])
			{
				if (inherits(try(
						effects.to <- includeInteraction(effects.to, shn1[k], shn2[k], shn3[k],
						name=nam[k],
						interaction1=c(int11[k],int12[k],int13[k]),
						interaction2=c(int21[k],int22[k],int23[k]),
						initialValue=initv[k],
						type=typ[k], fix=fixx[k], test=tests[k], random=rand[k],
						verbose=FALSE, character=TRUE), 
					silent=TRUE), "try-error"))
				{
					stop(stopMessage)
				}
			}
			else
			{
				if (inherits(try(
					effects.to <- includeInteraction(effects.to, shn1[k], shn2[k],
						name=nam[k],
						interaction1=c(int11[k],int12[k]),
						interaction2=c(int21[k],int22[k]),
						initialValue=initv[k],
						type=typ[k], fix=fixx[k], test=tests[k], random=rand[k],
						verbose=FALSE, character=TRUE), 
					silent=TRUE), "try-error"))
				{
					stop(stopMessage)
				}
			}
        }
		sienaMessage("\n")
    }
    effects.to
}

update_specification <- function(x, ...) UseMethod("update_specification", x)

##@update_specification Methods add specified effects from other effects object
update_specification.sienaEffects <- function(x, effects.from,
					effects.extra=NULL, name.to=NULL, name.from=NULL, ...){
	updateSpecification(effects.to=x, effects.from=effects.from,
		effects.extra=effects.extra, name.to=name.to, name.from=name.from)
}

