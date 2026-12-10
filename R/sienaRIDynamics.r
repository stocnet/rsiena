#/******************************************************************************
# * SIENA: Simulation Investigation for Empirical Network Analysis
# *
# * Web: https://www.stats.ox.ac.uk/~snijders/siena/
# *
# * File: sienaRIDynamics.r
# *
# * Description: Used to determine, print, and plots relative importances of effects
# * in sequences of simulated mini-steps
# *****************************************************************************/

##@interpret_size_dynamics
interpret_size_dynamics <- function(data, ans=NULL, theta=NULL, 
				algorithm=NULL, effects=NULL, depvar=NULL, intervalsPerPeriod=NULL, 
				n3 = NULL, useChangeContributions = FALSE,
				silent = TRUE, seed = NULL)
{
	if (!(inherits(data, "sienadata") | inherits(data, "siena")))
	{
		stop("data is not a legitimate Siena data specification")
	}
	depvarNames <- names(data$depvars)
	if (is.null(depvar))
	{
		## (depvar stayed NULL, after a warning naming the first variable)
		depvar <- depvarNames[1]
		if (length(depvarNames) > 1)
		{
			warning("The data have more than one dependent variable; ",
				"relative importances are calculated for ", depvar,
				". Use depvar to choose another one.", call. = FALSE)
		}
	}
	else if (!(depvar %in% depvarNames))
	{
		stop("'depvar' is not a name of a dependent variable")
	}
	if(!is.null(intervalsPerPeriod))
	{
		if(is.numeric(intervalsPerPeriod))
			{
				intervalsPerPeriod <- as.integer(intervalsPerPeriod)
			} else {
				intervalsPerPeriod <- NULL
				warning("'intervalsPerPeriod' has to be of type 'numeric'; used default settings")
			}
		}
	if(is.null(intervalsPerPeriod))
	{
			intervalsPerPeriod <- 10
	}
	if(!is.null(ans))
	{
		## Take from ans if available
		if (!inherits(ans, "sienaFit"))
		{
			stop("ans is not a legitimate Siena fit object")
		}
		paras <- c(ans$rate, ans$theta)
		algo <- ans$x
		effs <- ans$effects # will be overwritten if conditional
		# could data also be taken from ans?
		if(ans$cconditional)
		{
			if(is.null(effects))
			{
				stop("In case of conditional estimation, the 'sienaEffects' object ",
					"has to be given to interpret_size_dynamics as effects.")
			}
			if(!inherits(effects, "sienaEffects"))
			{
				stop("effects is not a legitimate Siena effects object")
			}
			effs <- effects
			if(!is.null(algorithm)||!is.null(theta))
			{
				warning("some information is multiply defined; results will be based ",
					"on 'theta' and 'algorithm' stored in 'ans' (as 'ans$theta', 'ans$x')")
			}
		} else {
			if(!is.null(algorithm)||!is.null(theta)||!is.null(effects))
			{
				warning("some information is multiply defined; results will be based ",
				"on 'theta', 'algorithm', and 'effects' stored in 'ans' ",
				"(as 'ans$theta', 'ans$x', 'ans$effects')")
			}
		}
		RIValues <- calculateRIDynamics(data = data, 
			ans=ans, 
			theta = paras, 
			algorithm = algo, 
			effects = effs, 
			depvar = depvar, 
			intervalsPerPeriod=intervalsPerPeriod, 
			n3 = n3, 
			useChangeContributions = useChangeContributions,
			silent = silent,
			seed = seed)
	} else {
		## Use theta, algorithm, and effects given in the function call
		if (!inherits(algorithm, "sienaAlgorithm"))
		{
			stop("algorithm is not a legitimate Siena algorithm specification")
		}
		if (!inherits(effects, "sienaEffects"))
		{
			stop("effects is not a legitimate Siena effects object")
		}
		if(!is.numeric(theta))
		{
			stop("theta is not a legitimate parameter vector")
		}
		if(length(theta) != sum(effects$include==TRUE))
		{
			if(length(theta) == sum(effects$include==TRUE & effects$type!="rate"))
			{
				stop("vector of model parameters has wrong dimension; ",
					"maybe rate parameters are missing")
			}
			stop("theta is not a legitimate parameter vector: ",
				"the number of parameters has to match the number of effects")
		}
		RIValues <- calculateRIDynamics(data = data, 
		ans= NULL, 
		theta = theta, 
		algorithm = algorithm, 
		effects = effects, 
		depvar = depvar, 
		intervalsPerPeriod=intervalsPerPeriod, 
		n3 = n3, 
		useChangeContributions = useChangeContributions,
		silent = silent,
		seed = seed)
	}
	RIValues
}

##@calculateRIDynamics calculateRIDynamics simulates sequences ministeps, 
## and aggregates the relative importances of effects over ministeps of same 
## time intervals
calculateRIDynamics <- function(data, 
	ans, 
	theta, 
	algorithm, 
	effects, 
	depvar, 
	intervalsPerPeriod=10, 
	returnActorStatistics=NULL, 
	n3 = NULL, 
	useChangeContributions = FALSE,
	silent = TRUE,
	seed = NULL)
{
    x <- algorithm # why not use algorithm directly?
	if(!is.null(seed))
	{
		if(is.numeric(seed))
		{
			x$randomSeed <- as.integer(seed) # (was x$seed, which is not used)
		} else {
			warning("'seed' has to be of type 'numeric' \n used default settings")
		}
	}
	if (!is.null(n3)) {
    	x$n3 <- as.integer(n3)
	}
	if (useChangeContributions) {
        if (is.null(ans) || is.null(ans$changeContributions)) {
            warning("useChangeContributions=TRUE, but 'ans' does not ",
				"contain 'changeContributions'. Will rerun siena07 to generate them.")
            useChangeContributions <- FALSE
        }
		if (!is.null(n3)) {
		    warning("n3 cannot be changed when useChangeContributions=TRUE; ",
				"using the number of chains stored in 'ans'.")
    		n3 <- NULL
		}
    }
    if (!useChangeContributions) 
	{
		x$nsub <- 0
        if (!is.null(ans)) 
		{
			prevAns <- ans
		} else {
			prevAns <- NULL
			effects$initialValue[effects$include] <- theta
		}
        ans <- siena07(
			x, 
			data=data, 
			effects=effects,
            prevAns=prevAns, 
			initC=FALSE, 
			returnDeps=FALSE, 
			returnChangeContributions=TRUE,
			silent = silent, batch=TRUE)
    }
	## all chains stored (x$n3 can be smaller: phase 3 has at least 50 runs)
	chains <- length(ans$changeContributions)
	periods <- data$observations-1
	effects <- effects[effects$include==TRUE,]
	noRate <- effects$type != "rate"
	thetaNoRate <- theta[noRate]
	effectNames <- effects$shortName[noRate]
	effectTypes <- effects$type[noRate]
	depvar <- depvar
#	networkName <- effects$name[noRate]
	networkInteraction <- effects$interaction1[noRate]
	effectIds <- paste(effectNames,effectTypes,networkInteraction, sep = ".")
	currentNetObjEffs <- effects$name[noRate] == depvar
	## Sums and numbers of the relative importances of the ministeps of
	## depvar, by period and interval, over all chains. (The values of a
	## ministep were put in a column of a table that was not emptied between
	## intervals, and the sum was divided by the number of columns.)
	nEff <- sum(currentNetObjEffs)
	sums <- lapply(1:periods, function(p) matrix(0, nEff, intervalsPerPeriod))
	counts <- lapply(1:periods, function(p) rep(0, intervalsPerPeriod))
	for (chain in (1:chains))
	{
		for(period in 1:periods)
		{
			contributions <- ans$changeContributions[[chain]][[1]][[period]]
			ministeps <- length(contributions)
			stepsPerInterval <- ministeps/intervalsPerPeriod
			interval <- 1
			for(ministep in seq_len(ministeps))
			{
				if(attr(contributions[[ministep]], "networkName") == depvar)
				{
					## distributions[1,] contains
					## the probabilities of the available choices in this micro-step
					## distributions[2,],distributions[3,],distributions[4,], ...contains
					## the probabilities of the available choices
					## if the parameter of the first, second, third ... effects is set to zero.
					distributions <- calculateDistributions(
						contributions[[ministep]], thetaNoRate[currentNetObjEffs])
					## If one wishes another measure
					## than the L^1-difference between distributions,
					## here is the right place
					## to call some new function instead of "L1D".
					ri <- standardize(L1D(distributions[1,],
							distributions[2:dim(distributions)[1],]))
					if (all(is.finite(ri))) # (not for steps without choice)
					{
						sums[[period]][, interval] <- sums[[period]][, interval] + ri
						counts[[period]][interval] <- counts[[period]][interval] + 1
					}
				}
				if (ministep > interval * stepsPerInterval)
				{
					interval <- min(interval + 1, intervalsPerPeriod)
				}
			}
		}
	}
	RIintervalValues <- lapply(1:periods, function(period)
		{
			means <- sweep(sums[[period]], 2, counts[[period]], "/")
			means[, counts[[period]] == 0] <- NA
			data.frame(means, row.names = effectIds[currentNetObjEffs])
		})
	RIDynamics <- NULL
	RIDynamics$intervalValues <-RIintervalValues
	RIDynamics$dependentVariable <- depvar
	RIDynamics$effectNames <- paste(effectTypes[currentNetObjEffs], " ",
						(effects$effectName[noRate])[currentNetObjEffs], sep="")
	class(RIDynamics) <- "sienaRIDynamics"
	attr(RIDynamics, "version") <- packageDescription(pkgname, fields = "Version")
	RIDynamics
}

standardize <- function(values = NULL)
{
	newValues <- values/sum(values)
	newValues
}


##@print.sienaRIDynamics Methods
print.sienaRIDynamics <- function(x, ...)
{
	if (!inherits(x, "sienaRIDynamics"))
	{
		stop("x is not of class 'sienaRIDynamics' ")
	}
	periods <- length(x$intervalValues)
	intervals <- length(x$intervalValues[[1]])
	effs <- length(x$effectNames)
	cat("\n  Relative importance of effects in micro-steps of dependent variable '",
		x$dependentVariable, "'. \n \n", sep="")
	cat(paste("  Periods between observations are divided into ", intervals, 
	" intervals. \n \n",sep=""))
	cat(paste("  Displayed results are aggregations over intervals:\n", sep=""))
	for(p in 1:periods){
		cat(paste("\n\nPeriod ",p,":\n", sep=""))
		colNames = paste("int ", 1:intervals, sep="")
		line1 <- paste(format("", width =52), sep="")
		line2 <- paste(format(1:effs,width=3), '. ', format(x$effectNames, 
			width = 45),sep="")
		col_index <- 0
		for(i in seq_along(colNames))
		{
			col_index <- col_index + 1
			line1 <- paste(line1, format(colNames[i], width=8),"  ", sep = "")
			line2 <- paste(line2, format(round(x$intervalValues[[p]][[i]], 4), 
				width=8, nsmall=4),"  ",sep="")
			if(col_index == 5)
			{
				line2 <- paste(line2, rep('\n',effs), sep="")
				cat(as.matrix(line1),'\n \n', sep='')
				cat(as.matrix(line2),'\n', sep='')
				line1 <- paste(format("", width =52), sep="")
				line2 <- paste(format(1:effs,width=3), '. ', 
					format(x$effectNames, width = 45),sep="")
				col_index<-0
			}
		}
		if(col_index>0)
		{
			line2 <- paste(line2, rep('\n',effs), sep="")
			cat(as.matrix(line1),'\n \n', sep='')
			cat(as.matrix(line2),'\n', sep='')
		}
	}
	invisible(x)
}
#
##@summary.sienaRIDynamics Methods
summary.sienaRIDynamics <- function(object, ...)
{
	x <- object # (x was not defined)
	if (!inherits(x, "sienaRIDynamics"))
	{
		stop("x is not of class 'sienaRIDynamics' ")
	}
	class(x) <- c("summary.sienaRIDynamics", class(x))
	x
}
##@print.summary.sienaRIDynamics Methods
print.summary.sienaRIDynamics <- function(x, ...)
{
	if (!inherits(x, "summary.sienaRIDynamics"))
	{
		stop("not a legitimate summary of a 'sienaRIDynamics' object")
	}
	print.sienaRIDynamics(x)
	invisible(x)
}


##@plot.sienaRIDynamics Methods
plot.sienaRIDynamics <- function(x, staticRI = NULL, col = NULL,
			ylim=NULL, width = NULL, height = NULL, legend = TRUE,
			legendColumns = NULL, legendHeight = NULL, cex.legend = NULL, ...)
{
	if(!inherits(x, "sienaRIDynamics"))
	{
		stop("x is not of class 'sienaRIDynamics' ")
	}
	if(!is.null(staticRI))
	{
		## interpret_size() gives class siena_sizes, with a component for each
		## dependent variable (only class sienaRI was accepted)
		if (inherits(staticRI, "siena_sizes"))
		{
			staticRI <- staticRI[[x$dependentVariable]]
		}
		if (is.null(staticRI$expectedRI))
		{
			warning("staticRI is not a result of interpret_size for this ",
				"dependent variable and is therefore ignored")
			staticValues <- NULL
		} else {
			if(staticRI$dependentVariable != x$dependentVariable)
			{
				warning("staticRI does not correspond to x and is therefore 
				ignored,\n staticRI and x do not refer to the same dependent variable")
				staticValues <- NULL
			}
			else if(length(staticRI$effectNames) != length(x$effectNames) || 
				sum(x$effectNames==staticRI$effectNames)!=length(x$effectNames))
			{
				warning("staticRI does not correspond to x and is therefore 
				ignored,\n staticRI and x do not refer to the same effects")
				staticValues <- NULL
			}
			else if(length(staticRI$expectedRI) != length(x$intervalValues))
			{
				warning("staticRI does not correspond to x and is therefore 
				ignored,\n staticRI and x do not refer to the same number of 
				observation moments")
				staticValues <- NULL
			}
			else
			{
				staticValues <- staticRI$expectedRI
			}
		}
	} else {
		staticValues <- NULL
	}
	if(legend)
	{
		if(!is.null(legendColumns))
		{
			if(is.numeric(legendColumns))
			{
				legendColumns <- as.integer(legendColumns)
			} else {
				legendColumns <- NULL
				warning("legendColumns has to be of type 'numeric' \n used 
					default settings")
			}
		}
		if(is.null(legendColumns))
		{
			legendColumns <- 2
		}
		if(!is.null(legendHeight))
		{
			if(is.numeric(legendHeight))
			{
				legendHeight <- legendHeight
			} else {
				legendHeight <- NULL
				warning("legendHeight has to be of type 'numeric' \n used 
					default settings")
			}
		}
		if(is.null(legendHeight))
		{
			legendHeight <- 1
		}
	}
	if(!is.null(height))
	{
		if(is.numeric(height))
		{
			height <- height
		} else {
			height <- NULL
			warning("height has to be of type 'numeric' \n used default settings")
		}
	}
	if(is.null(height))
	{
		if(legend)
		{
			height <- 4
		} else {
			height <- 3
		}
	}

	if(!is.null(width))
	{
		if(is.numeric(width))
		{
			width <- width
		} else {
			width <- NULL
			warning("width has to be of type 'numeric' \n used default settings")
		}
	}
	if(is.null(width))
	{
		width <- 8
	}

	if(!is.null(cex.legend))
	{
		if(is.numeric(cex.legend))
		{
			cex.legend <- cex.legend
		} else {
			cex.legend <- NULL
			warning("cex.legend has to be of type 'numeric' \n used default 
				settings")
		}
	}
	if(is.null(cex.legend))
	{
		cex.legend <- 1
	}

	if(!is.null(col))
	{
		cl <- col
	}
	if(is.null(col))
	{
		alph <- 175
		green <- rgb(127, 201, 127,alph, maxColorValue = 255)
		lila <-rgb(190, 174, 212,alph, maxColorValue = 255)
		orange <- rgb(253, 192, 134,alph, maxColorValue = 255)
		yellow <- rgb(255, 255, 153,alph, maxColorValue = 255)
		blue <- rgb(56, 108, 176,alph, maxColorValue = 255)
		lightgray <- rgb(184,184,184,alph, maxColorValue = 255)
		darkgray <- rgb(56,56,56,alph, maxColorValue = 255)
		gray_color <- rgb(120,120,120,alph, maxColorValue = 255)
		pink <- rgb(240,2,127,alph, maxColorValue = 255)
		brown <- rgb(191,91,23,alph, maxColorValue = 255)
		cl <- c(green,lila,orange,yellow,blue,lightgray,darkgray,gray_color,pink,brown)
		while(length(cl)<length(x$effectNames)){
			alph <- (alph+75)%%255
			green <- rgb(127, 201, 127,alph, maxColorValue = 255)
			lila <-rgb(190, 174, 212,alph, maxColorValue = 255)
			orange <- rgb(253, 192, 134,alph, maxColorValue = 255)
			yellow <- rgb(255, 255, 153,alph, maxColorValue = 255)
			blue <- rgb(56, 108, 176,alph, maxColorValue = 255)
			lightgray <- rgb(184,184,184,alph, maxColorValue = 255)
			darkgray <- rgb(56,56,56,alph, maxColorValue = 255)
			gray_color <- rgb(120,120,120,alph, maxColorValue = 255)
			pink <- rgb(240,2,127,alph, maxColorValue = 255)
			brown <- rgb(191,91,23,alph, maxColorValue = 255)
			cl <- c(cl,green,lila,orange,yellow,blue,lightgray,darkgray,gray_color,pink,brown)
		}
	}
#	bordergrey <-"gray25"
	values <- x$intervalValues
	periods <- length(values)
	effectNames <- x$effectNames
	effectNumber <- length(effectNames)
	lineTypes <- rep("solid",effectNumber)
	legendNames <- effectNames
	if(is.null(ylim))
	{
		ylim <-c(0,ceiling(max(unlist(values), na.rm=TRUE)*10)*0.1)
	} else {
		ylim <-ylim
	}
	## restore the graphical parameters of the user afterwards
	oldpar <- par(no.readonly = TRUE)
	on.exit(par(oldpar))
	if(legend)
	{
		layout(rbind(1:periods, rep(periods+1,periods)),
				widths=rep(4, periods),heights=c(3,legendHeight))
	} else {
		layout(rbind(1:periods),widths=rep(4, periods),heights=c(3))
	}
#	par( oma = c( 1, 3, 1, 3 ),mar = par()$mar+c(-5,-4.1,-4,-2.1), xpd=T )
	par(oma = c(1, 3, 1, 3), mar = c(0.1, 0.1, 0.1, 0.1), xpd = TRUE)
	for(period in 1:periods){
		timeseries<-ts(t(values[[period]]))
		plot.ts(timeseries, plot.type = "single",  col = cl,
				lty = lineTypes, lwd = rep(1.5,effectNumber), bty = "n",
				xaxt = "n",yaxt = "n", ylab ="", xlab = "", ylim = ylim)
		for(eff in 1:effectNumber)
		{
			points(ts(t(values[[period]]))[,eff], col = cl[eff], type = "p", pch = 20)
			if(!is.null(staticValues))
			{
				points(xy.coords(1,staticValues[[period]][eff]),col = cl[eff],
						type = "p", pch = 1, cex = 1.75)
			}
		}
		ax <- ((ylim[1]*10):(ylim[2]*10))/10
		if(period==1){
			if(period == periods){
				axis(4, ax)
				axis(2, ax)
			}else{
				axis(4, ax, labels = FALSE)
				axis(2, ax)
			}
		} else if(period == periods) {
			axis(4, ax)
			axis(2, ax, labels = FALSE)
		} else {
			axis(2, ax, labels = FALSE)
			axis(4, ax, labels = FALSE)
		}
	}
	if(legend)
	{
		plot(c(0,1), c(0,1), col=rgb(0,0,0,0),axes=FALSE,  ylab = "", xlab = "")
		legend(0, 1, legendNames, col = cl[1:effectNumber], lwd = 2,
				lty = lineTypes, ncol = legendColumns, bty = "n",cex=cex.legend)
	}
	invisible(cl)
}
