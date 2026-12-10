#/******************************************************************************
# * SIENA: Simulation Investigation for Empirical Network Analysis
# *
# * Web: https://www.stats.ox.ac.uk/~snijders/siena
# *
# * File: print07report.r
# *
# * Description: This module contains the code to produce the report on a
# * siena07 model fit.
# *****************************************************************************/
##@PrintReport siena07 Print report
PrintReport <- function(z, x)
{
	types <- attr(z$f, "types")
	Report('\n\n', outf)
	if (x$nsub == 0 && x$simOnly)
	{
		Heading(2, outf, "Simulation Results.")
	}
		else
	{
		Heading(2, outf, "Estimation Results.")
	}
	if (!z$OK)
	{
	Report("Error end of estimation algorithm\n", outf)
	}
	else
	{
		if (x$simOnly)
		{
			Report("Regular end of simulation algorithm.\n", outf)
			Report(c("Total of", z$n, "iteration steps.\n\n"), outf)
			Report(c("Total of", z$n, "iteration steps.\n\n"), bof)
			Heading(3, outf, "Parameter values")
		}
		else
		{
			Report("Regular end of estimation algorithm.\n", outf)
			Report(c("Total of", z$n, "iteration steps.\n\n"), outf)
			Report(c("Total of", z$n, "iteration steps.\n\n"), bof)
			Heading(3, outf, "Estimates and standard errors")
		}
		Heading(3, bof, "Estimates and standard errors")
		if (z$cconditional) ## deal with rate parameter
		{
			Report('Rate parameters:\n', outf)
			Report('Rate parameters:\n', bof)
			if (length(z$rate) == 1)
			{
				if (length(attr(z$f,'netnames')) == 1)
				{
					Report(format(' 0. Rate parameter', width = 43), outf)
					Report(format(' 0. Rate parameter', width = 43), bof)
				}
				else
				{
					Report(format(' 0. Rate parameter of conditioning variable',
									 width = 43), outf)
					Report(format(' 0. Rate parameter of conditioning variable',
									 width = 43), bof)
				}
				Report(format(round(z$rate[1], digits = 4), width = 9), outf)
				Report(format(round(z$rate[1], digits = 4), width = 9), bof)
				Report(c('  (', format(round(z$vrate[1], digits = 4),
										width = 9), ')\n'), sep = '', outf)
				Report(c('  (', format(round(z$vrate[1], digits = 4),
										width = 9), ')\n'), sep = '', bof)
			}
			else ## observations > 2
			{
				nn <- length(z$rate)
				nnstr <- format(as.character(1:nn),width=2,justify='left')
				if (is.null(z$f$nDepvars) || z$f$nDepvars == 1)
				{
					tmp <- paste(' 0.', nnstr, ' Rate parameter period ',
									1:nn, '  ',
									format(round(z$rate,4),width=9),
									'  (',format(round(z$vrate,4),width=9),
									')\n', sep = '')
				} else{
					tmp <- paste(' 0.', nnstr,
									'Rate parameter cond. variable period ',
									1:nn, '  ',
									format(round(z$rate,4),width=9),
									'  (',format(round(z$vrate,4),width=9),
									')\n',sep='')
				}
				Report(tmp, outf, sep='')
				Report(tmp, bof, sep='')
			}
			Report('\nOther parameters:\n', outf)
			Report('\nOther parameters:\n', bof)
		}
		# Effects shown: without the GMoM statistics. One vector for all
		# columns; before, the "fixed" labels with GMoM were indexed over
		# all effects into the shorter vector of shown ones, and with
		# simOnly the estimates were not shortened.
		shown <- if (gmm(x)) !z$gmmEffects else rep(TRUE, z$pp)
		netTypes <- z$requestedEffects$netType
		isBehav <- netTypes %in% c("behavior", "continuous")
		nBehavs <- sum(types %in% c("behavior", "continuous"))
		nNetworks <- length(types) - nBehavs
		if (nBehavs > 0 && nNetworks > 0)
		{
			Report("Network Dynamics\n", outf)
		}
		if (!x$simOnly)
		{
			fixedShown <- z$fixed[shown]
			okVar <- diag(z$covtheta) >= 0.0 | fixedShown
			ses <- ifelse(okVar,
					paste('  (', sprintf("%9.4f", sqrt(diag(z$covtheta))),
										 ')', sep=''), '  ---')
			if (!all(fixedShown))
			{
				ses[fixedShown] <- '  (  fixed  )'
			}
			theta <- ifelse(okVar, sprintf("%9.4f", z$theta[shown]), ' ---')
		}
		else
		{
			theta <- sprintf("%9.4f", z$theta[shown])
			ses <- rep('  ', sum(shown))
		}
		behIndex <- which(netTypes == "behavior")
		behNames <- unique(z$requestedEffects$name[behIndex])
		if (length(behNames) > 1)
		{
			z$requestedEffects$effectName[behIndex] <- paste('<',
				match(z$requestedEffects$name[behIndex], behNames), '> ',
				z$requestedEffects$effectName[behIndex], sep='')
		}
		typesp <- ifelse (z$requestedEffects$type %in% c("eval", "rate"),
						 ":  ", ": ")
		typetxt <- ifelse (z$requestedEffects$type == "creation", "creat",
						  z$requestedEffects$type )
		tmp <- paste(typetxt, typesp, z$requestedEffects$effectName,
			sep = '')[shown]
		lines <- paste(sprintf("%2d", seq_len(sum(shown))), '. ',
			format(substr(tmp, 1, 60), width=60), theta, ses, '\n', sep='')
		if (nBehavs > 0 && nNetworks > 0)
		{
			# (this split the text where "<number of network effects + 1>. "
			# first occurred)
			behShown <- isBehav[shown]
			tmp1 <- paste(lines[!behShown], collapse='')
			tmp2 <- paste(lines[behShown], collapse='')
			Report(tmp1, outf)
			Report(tmp1, bof)
			Report('\nBehavior Dynamics\n', outf)
			Report(tmp2, outf)
			Report(tmp2, bof)
		}
		else
		{
			tmp <- paste(lines, collapse='')
			Report(tmp, outf)
			Report(tmp, bof)
		}
		Report('\n', outf)
		Report('\n', bof)
		if (z$cconditional && length(attr(z$f, 'netnames')) > 1)
		{
			Report(c('For conditional estimation, ',
						'the standard errors of rate parameters\n',
						'not used for conditioning are unreliable.\n'), outf)
		}
		if (x$simOnly)
		{
			Heading(3, outf, "Simulated statistics")
			if (z$thetaFromFile)
			{
				Report('Note: Parameters in Phase 3 were varying. \n', bof)
				Report('Note: Parameters in Phase 3 were varying. \n', outf)
			}
			Report('Estimated means and standard deviations, standard errors of the mean \n', bof)
			Report('Estimated means and standard deviations, standard errors of the mean \n', outf)
			dmsf <- diag(z$msf)
# sf and cov.dev may be dropped - just for now (07-10-13) I keep them in
#			sf <- colMeans(z$sf)
			mean.stats <- colMeans(z$sf) + z$targets
#			cov.dev <- z$msf
			sem <- sqrt(dmsf/dim(z$sf)[1])
			if (x$dolby && !z$thetaFromFile)
			{
				scores <- apply(z$ssc, c(1,3), sum)  # z$nit by z$pp matrix
				mean.scores <- colMeans(scores)
				mean.stats <- mean.stats - (z$regrCoef * mean.scores)
				sem <- sem*sqrt(1 - (z$regrCor)^2)
			}
			mymess1 <- paste(format(1:z$pp,width=3), '. ',
				format(z$requestedEffects$functionName, width = 56),
				format(round(mean.stats, 3), width=8, nsmall=3), ' ',
				format(round(sqrt(dmsf), 3) ,width=8, nsmall=3), ' ',
				format(round(sem, 4) ,width=8, nsmall=4), sep='')
			PrtOutMat(as.matrix(mymess1), outf)
			PrtOutMat(as.matrix(mymess1), bof)
			if (x$dolby && !z$thetaFromFile)
			{
				Report('Standard errors of the mean are less than s.d./sqrt(n) \n', outf)
				Report('because of regression on scores (Dolby option). \n', outf)
			}
		}
		else
		{
			Heading(3, outf, "Covariance matrices")
			if (all(is.na(z$covtheta)))
			{
				Report(c('There is a linear dependency between the parameter estimates\n',
						'therefore the covariance matrix should not be used.\n\n'),
					outf)
			}
			else
			{
				Report(c("Covariance matrix of estimates",
						"(correlations below diagonal):\n"), outf)
				covcor <- z$covtheta
				correl <- z$covtheta/sqrt(diag(z$covtheta))[row(z$covtheta)]/
					sqrt(diag(z$covtheta))[col(z$covtheta)]
				covcor[lower.tri(covcor)] <- correl[lower.tri(correl)]
				PrtOutMat(format(round(covcor, digits = 3), width = 10), outf)
				Report(c('Derivative matrix of expected statistics X by',
						'parameters and\n'), outf)
				Report(c("covariance/correlation matrix of X can be found using\n",
						"summary(ans) within R,",
						" or by using the 'verbose' option in Siena07.\n "),
					sep = "", outf)
				Report(c("Derivative matrix of expected statistics X by",
						"parameters:\n\n"), lf)
				PrtOutMat(z$dfrac, lf)
				Report('Covariance matrix of X (correlations below the diagonal):\n',
					lf)
				covcor <- z$msf
				correl <- z$msf/sqrt(diag(z$msf))[row(z$msf)]/
					sqrt(diag(z$msf))[col(z$msf)]
				covcor[lower.tri(covcor)] <- correl[lower.tri(correl)]
				PrtOutMat(format(round(covcor, digits = 3), width = 10), lf)
				Report('\n', outf)
				Report('\n', lf)
			}
		}
	}

}
