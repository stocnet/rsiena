##/*****************************************************************************
## * SIENA: Simulation Investigation for Empirical Network Analysis
## *
## * Web: https://www.stats.ox.ac.uk/~snijders/siena
## *
## * File: sienaprint.r
## *
## * Description: This file contains the print and summary modules for the
## * classes siena, sienaFit, sienaDependent, and sienaAlgorithm
## * Note: $requestedEffects used everywhere instead of $effects,
## * because the latter also includes all main effects corresponding to
## * included interaction effects,
## * even if these main effects were not requested.
## *
## ****************************************************************************/

##@printWithLineMax for print.siena; prints character strings
printWithLineMax <- function(heading, contents, contentkinds){
# function to print contents with categories contentkinds
# with a heading; line length maximum 4 + 60
# heading is a character string,
# contents and contentkinds are characters strings of the same length
    if (length(contents) != length(contentkinds))
    {
        stop("Error in printWithLineMax: contents and contentkinds have different length")
    }
    vsets <- unique(contentkinds)
    for (vk in vsets)
    {
        cat(heading, "<", vk, "> : \n")
        contentk <- contents[contentkinds==vk]
        cumlength <- 0
        cat("   ")
        for (k in seq_along(contentk))
        {
            cumlength <- cumlength + nchar(contentk[k])
            if (cumlength > 60)
            {
                cat("\n   ")
                cumlength <- 0
            }
            cat(contentk[k])
            if (k < length(contentk)){cat(", ")}                
        }
        cat("\n")
    }
    cat("\n")
}   
##@print.sienadata Methods
print.sienadata <- function(x, ...)
{
    ##@onlys internal print.siena; prints matrix attributes of x$depvar
    onlys <- function(x, attrib){
    # function to print the attribute attrib (character string)
    # of object x$depvars
    # This attribute must be a logical matrix
    # with named columns, and rows indicating periods.
        textattr <- attrib # (deparse gave the name with quotes)
        uponlys <- as.matrix(sapply(x$depvars, function(y){attr(y,attrib)}))
        if (x$observations == 2)
        # only one period
        {
            uponlys <- t(uponlys)
        }
        # now rows are periods; columns are dependent variables
        for (j in seq_len(dim(uponlys)[2]))
        {
            if (any(uponlys[,j]))
            {
                cat(textattr)
                cat(":  ", colnames(uponlys)[j], ":    ", sep="")
                if (all(uponlys[,j]))
                {
                    cat("all periods\n")
                }
                else
                {
                    word <-
                        ifelse((sum(uponlys[,j]) <= 1), "period ", "periods ")
                    cat(word)
                    cat(which(uponlys[,j]), sep=", ")
                    cat("\n")
                }
            }
        }
    }
# begin main method siena.print proper
    if ((!inherits(x, "sienadata")) & (!inherits(x, "siena")))
    {
        stop("not a legitimate Siena data object")
    }
    cat('Dependent variables: ', paste(names(x$depvars), collapse=", "), "\n")
    cat('Number of observations:', x$observations, "\n\n")
    if (length(x$compositionChange) > 0)
    {
        cat('With composition change.\n')
    }
    if (!is.null(x$nodeSets))
    {
        tmp <- sapply(x$nodeSets, length)
        if (length(x$nodeSets) <= 1)
        {
            tmp <- c('Nodeset        ' = 'Number of nodes', tmp)
        }
        else
        {
            tmp <- c('Nodesets       ' = 'Number of nodes', tmp)
        }
        print(tmp, quote=FALSE)
        cat("\n")
    }

    has.set <- hasSettings(x)
    for (j in (seq_along(x$depvars)))
    {
        xj <- x$depvars[[j]]
        mymat <- matrix("", 7, 2)
        mymat[1,] <- c("Dependent variable", attr(xj, "name"))
        mymat[2,] <- c("Type",               attr(xj, "type"))
        if (attr(xj,"type") == "oneMode")
        {
            if (attr(xj,"symmetric"))
            {
                mymat[2,2] <- paste(mymat[2,2],", symmetric", sep="")
            }
        }
        mymat[3,] <- c("Observations",       attr(xj,  "netdims")[3])
        if (attr(xj, "type") == "bipartite")
        {
            mymat[4,] <- c("First nodeset ", attr(xj, "nodeSet")[1])
            mymat[5,] <- c("Second nodeset ",attr(xj, "nodeSet")[2])
            nrows <- 5
        }
        else
        {
            mymat[4,] <- c("Nodeset ", attr(xj, "nodeSet"))
            nrows <- 4
        }
        if (attr(xj, "type") %in% c("behavior", "continuous"))
        {
            mymat[nrows+1,] <- c("Range",
                paste(signif(attr(xj, "range2"), 4),  collapse=" - "))
        }
        else
        {
            mymat[nrows+1,] <- c("Densities",
                paste(signif(attr(xj, "density"), 2),  collapse=" "))
        }
        mymat2 <- apply(mymat[0:nrows+1,], 2, format)
        write.table(mymat2, row.names=FALSE, col.names=FALSE, quote=FALSE)
        if (has.set[j]){
            cat("\nSettings\n")
            dts <- describeTheSetting(xj)
            dts <- matrix(c(colnames(dts), t(dts)), 3, 5, byrow=TRUE)
            mymat3 <- apply(dts[,1:5], 2, format)
            write.table(mymat3, row.names=FALSE, col.names=FALSE, quote=FALSE)
        }
        cat("\n")
    }

    if (length(x$cCovars) > 0)
    {
        vnodesets <- sapply(x$cCovars, function(v){attr(v,"nodeSet")})
        printWithLineMax("Constant covariates for node set", names(x$cCovars), vnodesets)   
    }
    if (length(x$vCovars) > 0)
    {
        vnodesets <- sapply(x$vCovars, function(v){attr(v,"nodeSet")})
        printWithLineMax("Changing covariates for node set", names(x$vCovars), vnodesets)
    }   
    if (length(x$dycCovars) > 0)
    {
        kindNodeSets <- rep("", length(x$dycCovars))
        for (k in seq_along(x$dycCovars))
        {
            kindNodeSets[k] <- paste(attr(x$dycCovars[[k]],"nodeSet"), collapse=", ")
        }
        printWithLineMax("Constant dyadic covariates for node sets", names(x$dycCovars), kindNodeSets)
    }
    if (length(x$dyvCovars) > 0)
    {
        kindNodeSets <- rep("", length(x$dyvCovars))
        for (k in seq_along(x$dyvCovars))
        {
            kindNodeSets[k] <- paste(attr(x$dyvCovars[[k]],"nodeSet"), collapse=", ")
        }
        printWithLineMax("Changing dyadic covariates for node sets", names(x$dyvCovars), kindNodeSets)
    }

    onlys(x, 'uponly')
    onlys(x, 'downonly')

    attrs <- attributes(x)
    higher <- attrs[["higher"]]
    disjoint <- attrs[["disjoint"]]
    atleastone <- attrs[["atLeastOne"]]
    if (any(higher))
    {
        higherSplit <- strsplit(names(higher)[higher], ",")
        report <- sapply(higherSplit, function(x)
           {
               paste(c("Network ", x[1], " is higher than network ", x[2],
                        ".\n"), sep="")
          })
        message("\n", report)
        message("This will be respected in the simulations. \n")
        message("If this is not desired, change attribute 'higher'.\n")
    }
    if (any(disjoint))
    {
        disjointSplit <- strsplit(names(disjoint)[disjoint],',')
        report <- sapply(disjointSplit, function(x)
           {
               paste(c("Network ", x[1], " is disjoint from network ",
                        x[2], ".\n"), sep="")
          })
        message("\n", report)
        message("This will be respected in the simulations. \n")
        message("If this is not desired, change attribute 'disjoint'.\n")
    }
    if (any(atleastone))
    {
        atLeastOneSplit <- strsplit(names(atleastone)[atleastone],',')
        report <- sapply(atLeastOneSplit, function(x)
           {
               paste(c("A link in at least one of networks ",
                        x[1], " and ", x[2],
                       " always exists.\n"), sep="")
          })
        message("\n", report)
        message("This will be respected in the simulations. \n")
        message("If this is not desired, change attribute 'atLeastOne'.\n")
    }
    invisible(x)
}
##@print.sienaGroup Methods
print.sienaGroup <- function(x, ...)
{
    if (!inherits(x, "sienaGroup"))
    {
        stop("not a legitimate Siena group data object")
    }
    att <- attributes(x)
    cat('Dependent variables: \n')
    cat(paste(att$netnames, ":", att$types,'\n'))
    cat('Total number of groups:', length(x),'\n')
    cat('Total number of periods:', att$observations,'\n')  
    if (length(x[[1]]$vCovars) > 0)
    {
        vnodesets <- sapply(x[[1]]$vCovars, function(v){attr(v,"nodeSet")})
        printWithLineMax("Changing covariates for node set", names(x[[1]]$vCovars), vnodesets)
    }       
    if (length(x[[1]]$dyvCovars) > 0)
    {
        kindNodeSets <- rep("", length(x[[1]]$dyvCovars))
        for (k in seq_along(x[[1]]$dyvCovars))
        {
            kindNodeSets[k] <- paste(attr(x[[1]]$dyvCovars[[k]],"nodeSet"), collapse=", ")
        }
        printWithLineMax("Changing dyadic covariates for node sets", names(x[[1]]$dyvCovars), kindNodeSets)
    }
    cat("\n")
    invisible(x)
}

##@print.sienaDependent Methods
print.sienaDependent <- function(x, ...)
{
    if (!inherits(x, "sienaDependent"))
    {
        stop("not a legitimate Siena dependent variable object")
    }
    mymat <- matrix("", 4, 2)
    mymat[1,] <- c("Type",               attr(x, "type"))
    mymat[2,] <- c("Observations",       attr(x,  "netdims")[3])
    if (attr(x, "type") == "bipartite")
    {
        mymat[3,] <- c("First nodeset ",
                        paste(attr(x, "nodeSet")[1], " (", attr(x, "netdims")[1],
                            " elements)", sep=""))
        mymat[4,] <- c("Second nodeset ",
                        paste(attr(x, "nodeSet")[2], " (", attr(x, "netdims")[2],
                            " elements)", sep=""))
        nrows <- 4
    }
    else
    {
        mymat[3,] <- c("Nodeset ",
                        paste(attr(x, "nodeSet"), " (", attr(x, "netdims")[1],
                            " elements)", sep=""))
        nrows <- 3
    }

    mymat <- apply(mymat, 2, format)
    write.table(mymat[1:nrows,], row.names=FALSE, col.names=FALSE, quote=FALSE)
    cat("\n")
    invisible(x)
}


checkOneNodeSet <- function(ns)
{
    d <- NULL
	if (ns != "Actors")
	{
		if (exists(ns))
		{
			if (inherits(eval(ns), "sienaNodeSet"))
			{
				d <- length(eval(ns))
			}
			else
			{
				sienaMessage(ns,"is not a sienaNodeSet object\n")
			}
		}
		else
		{
			sienaMessage(ns,"does not yet exist\n")
		}
	}
    d
}


checkBothNodeSets <- function(x)
{
    ns1 <- str2lang(attr(x,"nodeSet")[1])
    ns2 <- str2lang(attr(x,"nodeSet")[2])
    d1 <- checkOneNodeSet(ns1)
    if (!is.null(d1))
    {
        if (d1 != attr(x,"vardims")[1])
        {
            sienaMessage("Note: dimensions of dyadic covariate and nodesets do not match for", ns1 , "\n")
        }
    }
	if (attr(x,"type") == "bipartite")
	{
		d2 <- checkOneNodeSet(ns2)
		if (!is.null(d2))
		{
			if (d2 != attr(x,"vardims")[2])
			{
				sienaMessage("Note: dimensions of dyadic covariate and nodesets do not match for", ns2 , "\n")
			}
		}	
	}
}

##@print.coDyadCovar Methods
print.coDyadCovar <- function(x, ...)
{
    if (!inherits(x, "coDyadCovar"))
    {
        stop("not a legitimate Siena constant dyadic covariate object")
    }
    cat("Constant", attr(x, "type"),  paste(attr(x,"vardims"),  collapse=" * "),
                "dyadic covariate with node sets", 
                paste(attr(x,"nodeSet"),  collapse=", "),"\n")
    checkBothNodeSets(x)
}

##@print.varDyadCovar Methods
print.varDyadCovar <- function(x, ...)
{
    if (!inherits(x, "varDyadCovar"))
    {
        stop("not a legitimate Siena varying dyadic covariate object")
    }
    cat("Varying", attr(x, "type"),  paste(attr(x,"vardims")[1:2],  collapse=" * "),
                "dyadic covariate with node sets", 
                paste(attr(x,"nodeSet"),  collapse=", "),"\n")
    cat("for", attr(x,"vardims")[3], "waves\n")
    checkBothNodeSets(x)
}

##@print.sienaFit Methods
print.sienaFit <- function(x, tstat=TRUE, ...)
{
    ## the name of the object, for the note where the simulations are; an
    ## expression (e.g. a pipe chain) is not a name (this stopped printing)
    objectName <- deparse1(substitute(x))
    if (!grepl("^[.]?[[:alpha:]][[:alnum:]._]*$", objectName))
    {
        objectName <- "x"
    }
    if (!inherits(x, "sienaFit"))
    {
        stop("not a legitimate Siena model fit")
    }
    if (!x$OK)
    {
        message("Error end of estimation algorithm\n")
    }
    else if (x$termination == "UserInterrupt")
    {
        message("User interrupted run, object possibly incomplete\n")
    }
    else
    {
        if (is.null(x$thetaFromFile))
        {
            x$thetaFromFile <- FALSE
        }
        if(x$x$simOnly)
        {
        cat("Parameter values used for simulations\n\n")
        }
        else
        {
            if (gmm(x))
            {
                cat("Estimated by Generalized Method of Moments\n\n")
            }
            if (x$maxlike)
            {
                cat("Estimated by Maximum Likelihood\n\n")
            }
        cat("Estimates, standard errors and convergence t-ratios\n\n")
        }
        tmp <- sienaFitThetaTable(x, tstat=tstat)
        mydf <- tmp$mydf
        mymat <- as.matrix(mydf)
        mymat[, 'value'] <- format(round(mydf$value, digits=4))
        if(x$x$simOnly)
        {
            mymat[, 'tstat'] <- ' '
        }
        else
        {
            mymat[, 'tstat'] <- paste(" ", format(round(mydf$tstat, digits=4)))
            mymat[is.na(mydf$tstat), 'tstat'] <- ' '
        }
        mymat[, 'se'] <- format(round(mydf$se, digits=4))
        mymat[, 'type'] <- format(mymat[, 'type'])
        mymat[, 'text'] <- format(mymat[, 'text'])
        mymat[mydf$row < 1, 'row'] <-
            format(mydf[mydf$row < 1, 'row'])
        mymat[mydf[,'row'] >= 1, 'row'] <-
            paste(format(mydf[mydf$row >= 1, 'row']), '.', sep='')
        if(x$x$simOnly)
        {
            if (x$thetaFromFile)
            {
                mymat <- rbind(c(rep("", 4), "Mean", "", "Standard", "",
                         ""),
                       c(rep("", 4), "  value", "", "Deviation", rep("", 2)), mymat)
            }
            else
            {
                mymat <- rbind(c(rep("", 4), "Parameter", "", "Standard", "",
                         ""),
                       c(rep("", 4), "  value", "", "Deviation", rep("", 2)), mymat)
            }
        }
        else
        {
            mymat <- rbind(c(rep("", 4), "Estimate", "", "Standard", "",
                         "Convergence"),
                       c(rep("", 6),  "  Error", "", "  t-ratio"), mymat)
        }
        mymat <- apply(mymat, 2, format)
        tmp1 <- apply(mymat, 1, function(x) paste(x, collapse=" "))
        addtorow <- tmp$addtorow
        for (i in seq_along(tmp1))
        {
            if (length(addtorow$command) > 0)
            {
                for (j in seq_along(addtorow$command))
                {
                    ii <- match(i-1, addtorow$pos[[j]])
                    if (!is.na(ii))
                        if (i == 2 | addtorow$command[j] == 'Network Dynamics')
                            cat( addtorow$command[j], '\n')
                        else
                            cat('\n', addtorow$command[j], '\n', sep='')
                }
            }
            cat(tmp1[i], '\n')
        }

        if(x$x$simOnly)
        {
            cat('\nSimulated means and standard deviations')
            if (x$thetaFromFile)
            {
                cat('\n')
            }
            else
            {
                cat(', standard errors of the mean \n')
            }
            if (x$x$maxlike)
            {
                cat('Note: statistics for ML simulations are score functions.\n')
            }
            dmsf <- diag(x$msf)
            mean.stats <- colMeans(x$sf) + x$targets
#  cov.dev may be dropped
#           cov.dev <- x$msf
            sem <- sqrt(dmsf/dim(x$sf)[1])
            if ((x$x$dolby) & (!x$thetaFromFile))
            {
                scores <- apply(x$ssc, c(1,3), sum)  # x$nit by x$qq matrix
                mean.scores <- colMeans(scores)
                mean.stats <- mean.stats - (x$regrCoef * mean.scores)
                sem <- sem*sqrt(1 - (x$regrCor)^2)
            }
# mean.stats is exactly the same as x$estMeans
            if (gmm(x))
            {
                selection <- which(x$requestedEffects$type=='gmm' |
                                x$requestedEffects$type=='rate')
            }
            else
            {
                selection <- seq_len(nrow(x$requestedEffects))
            }
            mymess1 <- paste(format(1:x$qq,width=3), '. ',
                    format(x$requestedEffects$functionName[selection], width = 56),
                    format(round(mean.stats, 3), width=8, nsmall=3), ' ',
                format(round(sqrt(dmsf), 3) ,width=8, nsmall=3), ' ', sep='')
            if (x$thetaFromFile)
            {
                mymess1 <- paste(mymess1, rep('\n',x$qq), sep='')
            }
            else
            {
                mymess1 <- paste(mymess1,
                    format(round(sem, 4) ,width=8, nsmall=4),
                    rep('\n',x$qq), sep='')
            }
            cat(as.matrix(mymess1),'\n', sep='')
            cat("\nSimulated statistics are in ", objectName,'$sf',sep="")
            if (x$returnDeps)
            {
                cat("\nand simulated dependent variables in ", objectName,
                    '$sims, where ', objectName,' is the created object.\n',sep="")
            }
            else
            {
                cat(", where", objectName, "is the created object.\n")
            }
        }
        else
        {
            cat(c("\nOverall maximum convergence ratio: ",
                    sprintf("%8.4f", x$tconv.max), "\n\n"))
        }
        if (sum(x$test) > 0)
        {
            sc.t <- score.Test(x)
            letter <- ifelse(sc.t$df == 1, '', 's')
            cat('\nScore test for ', sc.t$df, ' parameter', letter, ':\n',
                'chi-squared = ', round(sc.t$chisquare,2),
                ', p = ', sprintf("%6.4f", sc.t$pvalue),'.\n', sep='')
        }

        if (any(x$x$MaxDegree > 0)) {
            cat('\nDegrees constrained to maximum values:\n')
            for (i in seq_along(x$x$MaxDegree)){
                    cat(names(x$x$MaxDegree)[i],':',x$x$MaxDegree[i],'\n')}
            cat('\n')
        }
        if (any(x$x$UniversalOffset > 0))
        {
    cat(' Offsets for symmetric networks, and for settings model (if any): \n')
            for (i in seq_along(x$x$UniversalOffset))
            {
                cat(names(x$x$UniversalOffset)[i],':',x$x$UniversalOffset[i],'\n')
            }
        }
        if (any(x$x$modelType != 1))
            {
            cat('\n Model Type:\n')
                for (i in seq_along(x$x$modelType))
                {
                    cat(names(x$x$modelType)[i],':',
                            ModelTypeStrings(x$x$modelType[i]),'\n')
                }
            cat('\n')
        }
        if (any(x$x$behModelType != 1))
            {
            cat('\n Behavioral Model Type:\n')
                for (i in seq_along(x$x$behModelType))
                {
                    cat(names(x$x$behModelType)[i],':',
                        BehaviorModelTypeStrings(x$x$behModelType[i]),'\n')
                }
            cat('\n')
        }

        try(if (x$errorMessage.cov > '')
                {warning('\nWarning:', x$errorMessage.cov, '\n')}, silent=TRUE)
            # "Try" for compatibility with previous versions
        cat("\nTotal of", x$n, "iteration steps.\n\n")

        if ((x$x$dolby) & (x$x$simOnly) & (!x$thetaFromFile))
        {
            cat('(Standard errors of the mean are less than s.d./',
                        sqrt(x$n),' \n', sep='')
        cat('because of regression on scores (Dolby option).) \n')
        }
        if (x$termination == "UserInterrupt")
        {
            warning(" \n*** Warning ***",
                "Estimation terminated early at user request.\n")
    }
    }
    invisible(x)
}

##@summary.sienaFit Methods
summary.sienaFit <- function(object, ...)
{
    if (!inherits(object, "sienaFit"))
    {
        stop("not a legitimate Siena model fit")
    }
    class(object) <- c("summary.sienaFit", class(object))
    object
}

##@print.summary.sienaFit Methods
print.summary.sienaFit <- function(x, matrices=TRUE, ...)
{
    if (!inherits(x, "summary.sienaFit"))
    {
        stop("not a legitimate summary of a Siena model fit")
    }
    print.sienaFit(x)

    if (x$maxlike)
    {
        cat('Autocorrelations during phase 3 : \n')
        sfl <- apply(x$sf, 2,
                       function(y)acf(y, plot=FALSE, lag.max=1)[[1]][[2]])
        cat(paste(format(1:x$pp, width=3), '. ',
                     format(sfl, width=8, digits=4),
                     '\n', collapse="", sep=""))
        cat ('\n')
    }

    if (sum(x$test) > 0) ## we have some score tests
    {
        testn <- sum(x$test)
        if (x$maxlike)
        {
            cat("Score test <c>\n\n")
        }
        else
        {
            cat("Generalised score test <c>\n\n")
        }
        cat("Testing the goodness-of-fit of the model restricted by\n")
        j <- 0
        for (k in 1:x$pp)
        {
            if (x$test[k])
            {
                j <- j + 1
                cat(c(" (", j, ")   ",
                      format(paste(x$requestedEffects$type[k], ":  ",
                                   x$requestedEffects$effectName[k],
                                   sep=""),
                             width=50), " = ",
                      sprintf("%8.4f", x$theta[k]),"\n"),
                    sep = "")
            }
        }
        cat("_________________________________________________\n")
        cat("                ")
        cat("   \n")
        if (testn > 1)
        {
            cat('Joint test:\n-----------\n')
        }
        cat(c('   c = ',sprintf("%8.4f", x$testresOverall),
              '   d.f. = ',j,'   p-value '), sep='')
        pvalue <- 1 - pchisq(x$testresOverall, j)
        if (!is.na(pvalue))
        {
            if (pvalue < 0.0001)
            {
                cat('< 0.0001\n')
            }
            else
            {
                cat(c('= ', sprintf("%8.4f\n", pvalue)), sep = '')
            }
        }
        else
        {
            cat('  NA\n') # (was Report() to an outf that does not exist here)
        }
        if (testn==1)
        {
            cat(c('\n   one-sided (normal variate): ',
                    sprintf("%8.4f", x$testresulto[1])), sep = '')
        }
        if (testn> 1)
        {
            cat('\n\n')
            for (k in 1:j)
            {
                cat(c('(', k, ') tested separately:\n'), sep='')
                cat('-----------------------\n')
                cat(' - two-sided:\n')
                cat(c('  c = ', sprintf("%8.4f", x$testresult[k]),
                        '   d.f. = 1  p-value '), sep = '')
                pvalue<- 1-pchisq(x$testresult[k],1)
                if (!is.na(pvalue))
                {
                    if (pvalue < 0.0001)
                    {
                        cat('< 0.0001\n')
                    }
                    else
                    {
                        cat(c('= ', sprintf("%8.4f", pvalue), '\n'), sep = '')
                    }
                }
                else
                {
                    cat('  NA\n')
                }
                cat(c(' - one-sided (normal variate): ',
                        sprintf("%8.4f", x$testresulto[k])), sep = '')
                if (k < j)
                {
                    cat('\n\n')
                }
            }
        }
        cat('    \n_________________________________________________\n\n')
        cat('One-step estimates: \n\n')
        for (i in 1 : x$pp)
        {
            onestepest <- x$oneStep[i] + x$theta[i]
            cat(c(format(paste(x$requestedEffects$type[i], ':  ',
                            x$requestedEffects$effectName[i], sep = ''),
                        width=50),
                    sprintf("%8.4f", onestepest), '\n'), sep = "")
        }
        cat('\n')
    }
    if ((matrices)&(x$OK)&(!is.null(x$covtheta)))
    {
        cat("Covariance matrix of estimates (correlations below diagonal)\n\n")
        covcor <- x$covtheta
        correl <- x$covtheta / sqrt(diag(x$covtheta))[row(x$covtheta)] /
            sqrt(diag(x$covtheta))[col(x$covtheta)]
        covcor[lower.tri(covcor)] <- correl[lower.tri(correl)]
        printMatrix(format(round(t(covcor),digits=3),width=12))
        cat("\nDerivative matrix of expected statistics X by parameters:\n\n")
        if (gmm(x))
        {
            printMatrix(format(round(x$gamma,digits=3),width=12))
        }
        else
        {
            printMatrix(format(round(x$dfra,digits=3),width=12))
        }
        cat("\nCovariance matrix of X (correlations below diagonal):\n\n")
        covcor <- x$msf
        correl <- x$msf / sqrt(diag(x$msf))[row(x$msf)] /
            sqrt(diag(x$msf))[col(x$msf)]
        covcor[lower.tri(covcor)] <- correl[lower.tri(correl)]
        printMatrix(format(round(t(covcor),digits=3),width=12))
    }
    invisible(x)
}

##@printMatrix Miscellaneous
printMatrix <- function(mat)
{
    cat(mat, sep=c(rep.int(' ', ncol(mat) - 1), '\n'))
}

##@print.sienaAlgorithm Methods
print.sienaAlgorithm <- function(x, ...)
{
    cat(' Siena Algorithm specification.\n')
    cat(' Project name:', x$projname, '\n')
    cat(' Use standard initial values:', x$useStdInits, '\n')
    cat(' Random seed:', objectOrNull(x$randomSeed),'\n')
    if (x$simOnly)
    {
        cat(' Simulation only', '\n')
    }
    else
    {
        if (is.numeric(x$n1)) cat(' Length of phase 1:', x$n1, '\n')
        if (!is.null(x$n2start))cat(' Length of first subphase:', x$n2start, '\n')
        cat(' Starting value of gain parameter:', x$firstg, '\n')
        cat(' Reduction factor for gain parameter:', objectOrNull(x$reduceg), '\n')
        cat(' Diagonalization parameter:', x$diagonalize, '\n')
        cat(' Double averaging after subphase:', x$doubleAveraging, '\n')
    }
    cat(' Dolby noise reduction:', x$dolby, '\n')
    if (any(x$MaxDegree > 0))
    {
        cat(' Restrictions on degree in simulations: ')
        cat(x$MaxDegree,'\n')
    }
    if (any(x$UniversalOffset > 0))
    {
        cat(' Offsets for universal setting: ')
        cat(x$UniversalOffset,'\n')
    }
    cat(' Method for calculation of derivatives:',
        c('Scores', 'Finite Differences')[as.numeric(x$FinDiff.method) + 1],
        '\n')
    cat(' Number of subphases in phase 2:', x$nsub, '\n')
    cat(' Number of iterations in phase 3:', x$n3, '\n')
    if (x$maxlike)
    {
        cat(" Estimation by maximum likelihood\n")
        cat(' multiplication factor:', x$mult, '\n')
    }
    else
    {
        if (is.na(x$cconditional))
        {
            cat(" Unconditional simulation if more than one dependent",
                "variable\n")
        }
        else
        {
            if (x$cconditional)
            {
                cat(" Conditional simulation:")
                if (x$condname != '')
                {
                    cat('conditioned on', x$condname, '\n')
                }
                else
                {
                    if (x$condvarno > 0)
                    {
                        cat('conditioned on variable number', x$condvarno, '\n')
                    }
                }
            }
            else
            {
                cat(" Unconditional simulation\n")
            }
        }
    }
    if (length(x$modelType) >= 1)
    {
        cat(" Model Type:\n")
        if (is.null(names(x$modelType)))
        {
            names(x$modelType) <- seq_along(x$modelType)
        }
        for (i in seq_along(x$modelType))
        {
            cat(sprintf(" %s: %d %s \n", names(x$modelType)[i], (x$modelType)[i],
                    ModelTypeStrings(x$modelType[i])))
        }
    }
    if (length(x$behModelType) >= 1)
    {
        cat(" Behavioral Model Type:\n")
        if (is.null(names(x$behModelType)))
        {
            names(x$behModelType) <- seq_along(x$behModelType)
        }
        for (i in seq_along(x$behModelType))
        {
            cat(sprintf(" %s: %s\n",
                    names(x$behModelType)[i], BehaviorModelTypeStrings(x$behModelType[i])))
        }
    }
    invisible(x)
}

##@objectOrNull Miscellaneous
objectOrNull <- function(x)
{
    if (is.null(x))
    {
        'NULL'
    }
    else
    {
        x
    }
}

##@averageTheta.last Miscellaneous
averageTheta.last <- function(z, groupOnly=0, nfirst=z$nwarm+1)
{
    ntot <- sum(!is.na(z$ThinPosteriorMu[,1]))
    ntott <- sum(!is.na(z$ThinParameters[,1,1]))

    if (nfirst > ntot)
    {
        stop('Sample did not come beyond warming')
    }
    if (nfirst > ntott)
    {
        stop(paste('nfirst =',nfirst,' > first dimension ThinParameters =',ntott))
    }
    thetaMean <- rep(NA, z$pp)
    postVarMean <- rep(NA, z$pp)
    for (group in 1:z$nGroup)
    {
        # (bayesRateMap: groups may have different numbers of periods)
        m <- bayesRateMap(z, group)
        thetaMean[m$cols] <-  colMeans(
                z$ThinParameters[nfirst:ntott, group,
                    m$slots, drop=FALSE], na.rm=TRUE)
        postVarMean[m$cols] <- apply(
                z$ThinParameters[nfirst:ntott,
                    group, m$slots, drop=FALSE], 3,
                    var, na.rm=TRUE)
    }

    if (is.null(z$priorRatesFromData))
    {
        z$priorRatesFromData <- 2
    }
# 2 is here the default; this is to achieve compatibility with earlier versions
    if (groupOnly != 0)
    {
        thetaMean[(z$set1)&(!z$basicRate)] <- colMeans(
                z$ThinParameters[nfirst:ntott, groupOnly,
                z$varyingGeneralParametersInGroup, drop=FALSE], na.rm=TRUE)
    }
    else
    {
        if ((z$priorRatesFromData <0) | z$incidentalBasicRates)
        {
        thetaMean[(z$set1)&(!z$basicRate)] <- colMeans(
                z$ThinPosteriorMu[nfirst:ntot, , drop=FALSE], na.rm=TRUE)
            postVarMean[z$varyingObjectiveParameters] <-
                sapply(1:(dim(z$ThinPosteriorSigma)[2]),
                    function(i){mean(z$ThinPosteriorSigma[nfirst:ntot,i,i], na.rm=TRUE)})
        }
        else
        {
    thetaMean[(z$set1)&(!z$basicRate)] <- colMeans(
                z$ThinPosteriorMu[nfirst:ntot,
                z$objectiveInVarying, drop=FALSE], na.rm=TRUE)
            postVarMean[z$varyingObjectiveParameters] <-
            sapply(1:(dim(z$ThinPosteriorSigma)[2]),
                function(i){mean(z$ThinPosteriorSigma[nfirst:ntot,i,i], na.rm=TRUE)}
                                                        )[z$objectiveInVarying]
    }
    }
        thetaMean[z$set2] <-
            colMeans(z$ThinPosteriorEta[nfirst:ntot,, drop=FALSE], na.rm=TRUE)
    thetaMean[z$fix & (!z$basicRate)] <- z$thetaMat[1,z$fix & (!z$basicRate)]
    list(thetaMean, postVarMean)
}

##@sdTheta.last Miscellaneous
sdTheta.last <- function(z, groupOnly=0, nfirst=z$nwarm+1)
{
    ntot <- sum(!is.na(z$ThinPosteriorMu[,1]))
    ntott <- sum(!is.na(z$ThinParameters[,1,1]))
    if (nfirst >= ntot-1)
    {
        stop('Sample did not come beyond warming')
    }
    sdTheta<- rep(NA, z$pp)
    for (group in 1:z$nGroup)
    {
        m <- bayesRateMap(z, group)
        sdTheta[m$cols] <- apply(
                    z$ThinParameters[nfirst:ntott,
                    group, m$slots, drop=FALSE], 3, sd)
    }
    if (is.null(z$priorRatesFromData))
    {
        z$priorRatesFromData <- 2
    }
# 2 is here the default; this is to achieve compatibility with earlier versions
    if (groupOnly != 0)
    {
        sdTheta[(z$set1)&(!z$basicRate)] <- apply(
                z$ThinParameters[nfirst:ntott, groupOnly,
                z$varyingGeneralParametersInGroup, drop=FALSE], 3, sd)
    }
    else
    {
        if ((z$priorRatesFromData <0) | z$incidentalBasicRates)
        {
        sdTheta[(z$set1)&(!z$basicRate)] <- apply(
                z$ThinPosteriorMu[nfirst:ntot, , drop=FALSE], 2, sd)
        }
        else
        {
        sdTheta[(z$set1)&(!z$basicRate)] <- apply(
                z$ThinPosteriorMu[nfirst:ntot,
                z$objectiveInVarying, drop=FALSE], 2, sd)
    }
    }
        sdTheta[z$set2] <-
            apply(z$ThinPosteriorEta[nfirst:ntot,, drop=FALSE], 2, sd)
    sdTheta
}

##@credValues Miscellaneous
credValues <- function(z, theProbs = c(0.025,0.975), tested = 0,
                        groupOnly=0, nfirst=z$nwarm+1)
{
    ntot <- sum(!is.na(z$ThinPosteriorMu[,1]))
    ntott <- dim(z$ThinParameters)[1]
    if (nfirst >= ntot-1)
    {
        stop('Sample did not come beyond warming')
    }
    credVals <- matrix(NA, length(z$set1), 5)
    cvp <- function(x, test0){c(quantile(x, probs=theProbs, na.rm=TRUE),
                                    1-(ecdf(x))(test0))}
    if (is.null(z$priorRatesFromData))
    {
        z$priorRatesFromData <- 2
    }
# 2 is here the default; this is to achieve compatibility with earlier versions
    if (groupOnly != 0)
    {
        credVals[(z$set1)&(!z$basicRate), 1:3] <- t(apply(
                z$ThinParameters[nfirst:ntott, groupOnly,
                z$varyingGeneralParametersInGroup, drop=FALSE], 3,
                        cvp, test0 = tested))
    }
    else
    {
        if ((z$priorRatesFromData <0) | z$incidentalBasicRates)
        {
            credVals[(z$set1)&(!z$basicRate), 1:3] <-
                t(apply(z$ThinPosteriorMu[nfirst:ntott,
                    , drop=FALSE], 2, cvp, test0 = tested))
            credVals[z$varyingObjectiveParameters, 4:5] <-
                t(sapply(1:(dim(z$ThinPosteriorSigma)[2]),
        function(i){cvp(z$ThinPosteriorSigma[nfirst:dim(z$ThinPosteriorSigma)[1],i,i],
                                    10)[1:2]} ))
        }
        else
        {
        credVals[(z$set1)&(!z$basicRate), 1:3] <-
            t(apply(z$ThinPosteriorMu[nfirst:ntott,
                z$objectiveInVarying, drop=FALSE], 2, cvp, test0 = tested))
        credVals[z$varyingObjectiveParameters, 4:5] <-
            t(sapply(1:(dim(z$ThinPosteriorSigma)[2]),
        function(i){cvp(z$ThinPosteriorSigma[nfirst:dim(z$ThinPosteriorSigma)[1],i,i],
                                    10)[1:2]}
        )[,z$objectiveInVarying])
    }
    }
    for (group in 1:z$nGroup)
    {
        m <- bayesRateMap(z, group)
        credVals[m$cols, 1:2] <-
            t(sapply(m$slots,
            function(xx){cvp(z$ThinParameters[nfirst:ntott, group,
                                                xx, drop=FALSE],0)[1:2]}))
    }
    if (any(z$set2))
    {
        credVals[z$set2,1:3 ] <-
            t(apply(z$ThinPosteriorEta[nfirst:dim(z$ThinPosteriorEta)[1],, drop=FALSE],
                                                                2, cvp, test0 = tested))
    }
    credVals
}

##@sienaFitThetaTable Miscellaneous
sienaFitThetaTable <- function(x, fromBayes=FALSE, tstat=FALSE, groupOnly=0, nfirst)
{
    if (fromBayes)
    {
        theEffects <- x$initialResults$requestedEffects
    }
    else
    {
        theEffects <- x$requestedEffects
        theEffects <- theEffects[which(theEffects$type!='gmm'),]
    }
    pp <- dim(theEffects)[1]
    if (is.null(x$thetaFromFile))
    {
        x$thetaFromFile <- FALSE
    }
    if (x$cconditional)
    {
        nrates <- length(x$rate)
    }
    else
    {
        nrates <- 0
    }
    if (!gmm(x))
    {
      xp <- pp
      pp <- pp + nrates
    }
    else
    {
      pp <- sum(x$requestedEffects$include==TRUE)
      xp <- pp - sum(x$requestedEffects$type=="gmm")
      pp <- xp + nrates
    }
    ## mydf stores the data before formatting
    if (fromBayes)
    {
        mydf <- data.frame(dummy=rep(" ", pp),
                       row=rep(0, pp),
                       type=rep("", pp),
                       text=rep(" ", pp),
                       value = rep(0, pp),
                       lParenthesis = rep("(", pp),
                       se = rep(0, pp),
                       rParenthesis = rep(")", pp),
                       tstat=rep(NA, pp),
                       cFrom=rep(NA, pp),
                       cTo=rep(NA, pp),
                       p=rep(NA, pp),
                       random=rep("", pp),
                       stringsAsFactors =FALSE)
        if (groupOnly == 0)
        {
            mydf <- cbind(mydf, data.frame(postSd=rep("", pp),
                       cSdFrom=rep("", pp),
                       cSdTo=rep("", pp),
                       stringsAsFactors =FALSE))
        }
    }
    else
    {
        mydf <- data.frame(dummy=rep(" ", pp),
                       row=rep(0, pp),
                       type=rep("", pp),
                       text=rep(" ", pp),
                       value = rep(0, pp),
                       lParenthesis = rep("(", pp),
                       se = rep(0, pp),
                       rParenthesis = rep(")", pp),
                       tstat=rep(NA, pp),
                       stringsAsFactors =FALSE)
    }

    ## add to row is the extra lines to put in to table if you wish
    addtorow <- list()
    addtorow$pos <- list()
    addsub <- 1
    if (nrates > 0) ## conditional
    {
        addtorow$command[addsub] <-
            'Rate parameters: '
        addtorow$pos[[addsub]] <- 2
        addsub <- addsub + 1
        if (length(x$rate) == 1)
        {
            mydf[1, 'row'] <- 0
            if (length(attr(x$f,'netnames')) == 1)
            {
                mydf[1, 'text'] <- 'Rate parameter'
            }
            else
            {
                mydf[1, 'text'] <- 'Rate parameter of conditioning variable'
            }
            if (x$x$simOnly)
            {
                mydf[1, 'se'] <- NA
                mydf[1, 'value'] <- NA
            }
            else
            {
                mydf[1, 'value'] <- x$rate[1]
                mydf[1, 'se'] <- x$vrate[1]
            }
            addtorow$command[addsub] <- 'Other parameters: '
            addtorow$pos[[addsub]] <- 3
            addsub <- addsub + 1
        }
        else ## observations > 2
        {
            nn <- length(x$rate)
            nnstr <- as.numeric(paste('0.', as.character(1:nn), sep=""))
            mydf[1:nn, 'row'] <- nnstr
            if (x$x$simOnly)
            {
                mydf[1:nn, 'se'] <- rep(NA, nn)
                mydf[1:nn, 'value'] <- rep(NA, nn)
            }
            else
            {
                mydf[1:nn, 'value'] <- x$rate
                mydf[1:nn, 'se'] <- x$vrate
            }
            if (length(x$f$types) == 1)
            {
                mydf[1:nn, 'text'] <- paste('Rate parameter period', 1:nn)
            }
            else
            {
                mydf[1:nn, 'text'] <-
                    paste('Rate parameter cond. variable period', 1:nn)
            }
            addtorow$command[addsub] <- 'Other parameters: '
            addtorow$pos[[addsub]] <- nn + 2
            addsub <- addsub + 1
        }
    }
    nBehavs <- sum(x$f$types == "behavior")
    nConts <- sum(x$f$types == "continuous")
    nNetworks <- length(x$f$types) - nBehavs - nConts
    if ((nConts > 0 || nBehavs > 0) && nNetworks > 0)
    {
        addtorow$command[addsub] <- "Network Dynamics"
        addtorow$pos[[addsub]] <- nrates + 2
        addsub <- addsub + 1
    }
    ses <- NULL
    if (!is.null(x$covtheta))
    {
      if (!gmm(x))
      {
        ses <- sqrt(diag(x$covtheta))
        ses[x$fixed] <- NA
      }
      else
      {
        ses <- sqrt(diag(x$covtheta))
        ses[x$fixed[-which(x$requestedEffects$type=="gmm")]] <- NA
      }
    }
    if (fromBayes)
    {
        atl <- averageTheta.last(x, groupOnly, nfirst = nfirst)
        theta <- atl[[1]]
        postSd <- sqrt(atl[[2]])
    }
    else
    {
        if (gmm(x))
        {
        theta <- x$theta[-which(x$requestedEffects$type=="gmm")]
        }
        else
        {
            theta <- x$theta
        }
        if (!is.null(x$covtheta))
        {
            theta[diag(x$covtheta) < 0.0] <- NA
        }
    }

    if (nBehavs > 0)
    {
        behEffects <- theEffects[theEffects$netType == 'behavior',]
        behNames <- unique(behEffects$name)
    }
    if (nBehavs > 1)
    {
        behEffects$effectName <- paste('<',
            (1:nBehavs)[match(behEffects$name,
                behNames)],
            '> ', behEffects$effectName,
            sep='')
        theEffects$effectName[theEffects$netType=='behavior'] <-
            behEffects$effectName
    }
    if (nConts > 0)
    {
        contEffects <- theEffects[theEffects$netType == 'continuous',]
        contNames <- unique(contEffects$name)
    }
    if (nConts > 1)
    {
        contEffects$effectName <- paste('<',
            (1:nConts)[match(contEffects$name,
                contNames)],
            '> ', contEffects$effectName,
            sep='')
        theEffects$effectName[theEffects$netType=='continuous'] <-
            contEffects$effectName
    }
      mydf[nrates + (1:xp), 'row'] <-  1:xp
      mydf[nrates + (1:xp), 'type' ] <- ifelse(theEffects$type == "creation",
                                               "creat", theEffects$type)
      mydf[nrates + (1:xp), 'text' ] <- theEffects$effectName
      mydf[nrates + (1:xp), 'value' ] <- theta

    if (fromBayes) # then nrates=0
    {
        mydf[nrates + (1:xp), 'se' ] <- sdTheta.last(x, groupOnly, nfirst=nfirst)
        mydf[nrates + (1:xp), 'random' ] <- NA
        credVal <- credValues(x, groupOnly = groupOnly, nfirst = nfirst)
        mydf[nrates + (1:xp), 'cFrom' ] <- credVal[,1]
        mydf[nrates + (1:xp), 'cTo' ] <- credVal[,2]
        mydf[nrates + (1:xp), 'p' ] <- credVal[,3]
        if (groupOnly == 0)
        {
        mydf[nrates + (1:xp), 'postSd' ] <- postSd
        mydf[nrates + (1:xp), 'cSdFrom' ] <- sqrt(credVal[,4])
        mydf[nrates + (1:xp), 'cSdTo' ] <- sqrt(credVal[,5])
            mydf[1:nrates, 'cFrom'] <- credVal[1:nrates,1]
            mydf[1:nrates, 'cTo'] <- credVal[1:nrates,2]
        }
    }
    else
    {
        if (!is.null(ses)) # (exists() also found a variable ses elsewhere)
        {
            mydf[nrates + (1:xp), 'se' ] <- ses
        }
    }
    if (!is.null(x$tstat))
    {
        mydf[1:nrates, "tstat"] <- NA
        mydf[nrates + (1:xp), 'tstat' ] <- x$tstat
    }

    if (nBehavs > 0 && nNetworks > 0)
    {
        nNetworkEff <- nrow(theEffects) - nrow(behEffects) -
            sum(theEffects$netType %in% c('continuous', 'sde'))
        addtorow$command[addsub] <-
            'Behavior Dynamics'
        addtorow$pos[[addsub]] <- nrates + 2 + nNetworkEff
        addsub <- addsub + 1
    }
    if (nConts > 0 && nNetworks > 0)
    {
        nNetworkAndBehEff <- nrow(theEffects) -
            sum(theEffects$netType %in% c('continuous', 'sde'))
        addtorow$command[addsub] <-
            'Continuous Behavior Dynamics'
        addtorow$pos[[addsub]] <- nrates + 2 + nNetworkAndBehEff
        addsub <- addsub + 1
    }
    return(list(mydf=mydf, addtorow=addtorow))
} # end sienaFitThetaTable

##@sienaFitCovarianceCorrelation Miscellaneous
sienaFitCovarianceCorrelation <- function(x)
{
    covcor <- x
    correl <- x/sqrt(diag(x))[row(x)]/ sqrt(diag(x))[col(x)]
    covcor[lower.tri(covcor)] <- correl[lower.tri(correl)]
    return(covcor)
}

##@xtable fake in case package not loaded
xtable <- function(x, ...)
{
    xtable::xtable(x, ...)
}

##@xtable.sienaFit Methods
xtable.sienaFit <- function(x, caption = NULL, label = NULL, align = NULL,
                            digits = NULL, display = NULL, ...)
{
    tmp <- sienaFitThetaTable(x)
    mydf <- tmp$mydf
    addtorow <- tmp$addtorow
    ## find out whether the type is html or latex
    dots <- substitute(list(...))[-1] ##first entry is the word 'list'
    if (!is.null(dots[["type"]]))
    {
        type <- dots[["type"]]
    }
    else
    {
        type <- "latex"
    }
    if (!is.null(addtorow$command))
    {
        if (type =="latex")
        {
            use <- addtorow$command != 'Network Dynamics'
    ## the \rule{0pt}{2.5ex}\relax gives a little bit extra vertical space
            addtorow$command <- paste('\\multicolumn{4}{l}{\\rule{0pt}{2.5ex}\\relax ', addtorow$command,
                                      '} \\\\ \n')
            use[1] <- FALSE
            addtorow$command[use] <- paste('\\\\ ', addtorow$command[use])
        }
        else ##html
        {
            ## use <- addtorow$command != 'Network Dynamics'
            addtorow$command <- paste("<TR> <TD colspan=9 align=left>",
                                      addtorow$command,
                                      "</TD> </TR> <TR> </TR> \n")
            ##  use[1] <- FALSE
            ##  addtorow$command[use] <- paste('\\\\ ', addtorow$command[use])
        }
    }
    else
    {
        addtorow <- NULL
    }
    mydf[mydf$row < 1, 'row'] <-
        format(mydf[mydf$row < 1, 'row'])
    mydf[mydf[,'row'] >= 1, 'row'] <- paste(format(mydf[mydf$row >= 1,
             'row']), '.', sep='')
    tmp <- list(xtable::xtable(mydf, caption=caption, label=label, align=align,
                               digits=digits, display=display),
                add.to.row=addtorow,
                include.colnames=FALSE, include.rownames=FALSE, ...)
    class(tmp) <- c("xtable.sienaFit", "xtable")
    tmp
}
##@print.xtable.sienaFit Methods
print.xtable.sienaFit <- function(x, ...)
{
    addtorow <- x[["add.to.row"]]
    if (!is.null(addtorow))
    {
        x$add.to.row$pos <- lapply(x$add.to.row$pos, function(x)x-2)
        do.call("print", x)
    }
    else
    {
        do.call("print", x[-2])
    }
    invisible(x)
}

##@print.chains.data.frame Methods
print.chains.data.frame <- function(x, ...)
{
    NextMethod(x)
    initState <- attr(x, "initialStateDifferences")
    endState <- attr(x, "endStateDifferences")
    if (nrow(initState) > 0)
    {
        cat("\n Initial State Differences:\n")
        print(initState)
    }
    if (nrow(endState) > 0)
    {
        cat("\n End State Differences:\n")
        print(endState)
    }
}

## extra for backward compatibility with siena objects
## created before version 1.6:

##@print.siena Methods
print.siena <- print.sienadata
