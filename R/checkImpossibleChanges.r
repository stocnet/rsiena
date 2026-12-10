##/*****************************************************************************
## * SIENA: Simulation Investigation for Empirical Network Analysis
## *
## * Web: https://www.stats.ox.ac.uk/~snijders/siena
## *
## * File: checkImpossibleChanges.r
## *
## * Description: This file contains the function checkImpossibleChanges
## * which checks for impossible changes from structural values to
## * different observed values.
## * Used for maximum likelihood and Bayesian estimation.
## *
## ****************************************************************************/
##args:x: Siena data object
## checkImpossibleChanges returns 1*I{any structural zero changed to 1} +
##                          2*I{any structural one changed to 0} +
##       10*I{any structural zero changed to NA and then changed to 1} +
##       20*I{any structural one  changed to NA and then changed to 0} 


notNetwork <- function(depv){
	!(attr(depv, 'type') %in% c("oneMode", "bipartite"))
}

## Number of observations and observation k of a dependent variable; a
## sparse network is a list of sparse matrices (the comparisons below keep
## them sparse).
nObservations <- function(dv)
{
	if (isTRUE(attr(dv, "sparse"))) length(dv) else dim(dv)[3]
}
observation <- function(dv, k)
{
	if (isTRUE(attr(dv, "sparse"))) dv[[k]] else dv[, , k]
}

##@checkImpossibleChanges checks for likelihood calculations
checkImpossibleChanges <- function(x)
{
	if (!(inherits(x, "sienadata") || inherits(x, "siena")))
	{
		stop('checkImpossibleChanges can only be applied to siena data objects')
	}
	isOne <- function(m) (m == 1) | (m == 11)
	isZero <- function(m) (m == 0) | (m == 10)
	## any tie with the value `from` at observation k - lag, NA in between
	## (lag 2), and a value that is not possible after it at observation k
	impossible <- function(dv, from, to, lag)
	{
		if (notNetwork(dv) || nObservations(dv) <= lag)
		{
			return(0)
		}
		1 * any(vapply((lag + 1):nObservations(dv), function(k)
		{
			r <- (observation(dv, k - lag) == from) & to(observation(dv, k))
			if (lag == 2)
			{
				r <- r & is.na(observation(dv, k - 1))
			}
			any(r, na.rm = TRUE)
		}, logical(1)))
	}
	xd <- x$depvars
# This is not complete; see the manual;
# it does not check for patterns 10, NA, ..., NA, 1
# where ... are all NA; neither for patterns 11, NA, ..., NA, 0
	max(sapply(xd, impossible, 10, isOne, 1)) +
		2 * max(sapply(xd, impossible, 11, isZero, 1)) +
		10 * max(sapply(xd, impossible, 10, isOne, 2)) +
		20 * max(sapply(xd, impossible, 11, isZero, 2))
}


##@checkZeroChanges checks for likelihood calculations
checkZeroChanges <- function(x)
{
	if (!(inherits(x, "sienadata") || inherits(x, "siena")))
	{
		stop('checkZeroChanges can only be applied to siena data objects')
	}
	## structural values as the values they stand for
	unstructural <- function(m)
	{
		if (is(m, "sparseMatrix"))
		{
			v <- m@x
			v[which(v == 10)] <- 0
			v[which(v == 11)] <- 1
			m@x <- v
		}
		else
		{
			m[which(m == 10)] <- 0
			m[which(m == 11)] <- 1
		}
		m
	}
	zeroChange <- function(dv){
		if (nObservations(dv) < 2)
		{
			return(0)
		}
		network <- !notNetwork(dv)
		1 * any(vapply(2:nObservations(dv), function(k)
		{
			a <- observation(dv, k - 1)
			b <- observation(dv, k)
			if (network)
			{
				a <- unstructural(a)
				b <- unstructural(b)
			}
			!any(a != b, na.rm = TRUE)
		}, logical(1)))
	}
	sum(sapply(x$depvars, zeroChange))
}