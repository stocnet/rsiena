\name{print.bayesTest}
\alias{print.bayesTest}
\alias{print.multipleBayesTest}
\alias{plot.bayesTest}
\alias{plot.multipleBayesTest}
\title{
  Print and plot methods for objects of type \code{multipleBayesTest}
}
\description{
  Print and plot methods are given for the results of the
  multi-parameter test produced by 
  \code{\link{test_parameter.sienaBayesFit}}.  
}
\usage{
\method{print}{multipleBayesTest}(x, descriptives=FALSE, ...)
\method{plot}{multipleBayesTest}(x, xlim=NULL, ylim=NULL, main=NULL, ...)
}
\arguments{
  \item{x}{A \code{\link{sienaBayesFit}} object,
    resulting from a call to \code{\link{multi_siena}.}}
  \item{descriptives}{Boolean: whether to print the posterior mean, s.d., and
     covariance matrix of the parameters included in the test.}
  \item{xlim}{Parameter \code{xlim} in \code{\link{plot}}; if \code{NULL},
   a sensible default will be used.}
  \item{ylim}{Parameter \code{ylim} in \code{\link{plot}}; if \code{NULL},
   a sensible default will be used.}
  \item{main}{Parameter \code{main} in \code{\link{plot}}; if \code{NULL},
    'posterior distances'.}
  \item{\dots}{Extra arguments.}
}
\value{
 \code{\link{test_parameter.sienaBayesFit}}  produces, 
 if \code{tested} is a vector or matrix,  
 an object of type \code{multipleBayesTest}. \cr
 \code{print.multipleBayesTest} prints the posterior \code{p}-value with an
     explanation; and the proportions of all sign patterns
     (of deviations from 0) in the sample from the posterior.\cr
 The \code{plot} presents a density plot 
 \code{plot.multipleBayesTest} plots the density function of 
  the posterior Mahalanobis distances \code{x$postDistances}.
  The observed distance is indicated by a vertical line (if within
  the plot window).\cr
}
\references{See the manual and \url{http://www.stats.ox.ac.uk/~snijders/siena/}
}
\author{Tom Snijders}
\seealso{\code{\link{multi_siena}}, \code{\link{print.sienaBayesFit}}}
\examples{
  Group1 <- as_dependent_rsiena(array(c(N3401, HN3401), dim=c(45, 45, 2)))
  Group3 <- as_dependent_rsiena(array(c(N3403, HN3403), dim=c(37, 37, 2)))
  Group4 <- as_dependent_rsiena(array(c(N3404, HN3404), dim=c(33, 33, 2)))
  Group6 <- as_dependent_rsiena(array(c(N3406, HN3406), dim=c(36, 36, 2)))
  dataset.1 <- make_data_rsiena(Friends = Group1)
  dataset.3 <- make_data_rsiena(Friends = Group3)
  dataset.4 <- make_data_rsiena(Friends = Group4)
  dataset.6 <- make_data_rsiena(Friends = Group6)
  FourGroups <- make_group_rsiena(
        list(dataset.1, dataset.3, dataset.4, dataset.6))
  FourEffects <- make_specification(FourGroups)
  FourEffects <- set_effect(FourEffects, transTrip)
  FourEffects <- set_effect(FourEffects, density, random=TRUE)
  FourEffects <- set_effect(FourEffects, recip, random=TRUE)
  print(FourEffects, includeRandoms=TRUE)
  # Note this also shows the "randomEffects" column.
  alg.ml <- set_algorithm_saom(prML=2, seed=531)
  alg_mcmc <- set_algorithm_mcmc(nprewarm=5, nwarm=5, nmain=20, 
                nrunMHBatches=4, nImproveMH=0)
\dontrun{
  multi_ans <- multi_siena(data=FourGroups, effects=FourEffects, 
       control_algo=alg.ml, control_mcmc=alg_mcmc, 
       silentstart=FALSE, saveFreq=0)
  multi_ans
  mbt  <- test_parameter(multi_ans, tested=c(2,3))
  mbt2 <- test_parameter(multi_ans, tested=c(2,3), 
                                    tested_null = c(2,0.6))
  print(mbt)
  print(mbt2)
# For the Mahalanobis distances of the simulated posterior 
# from the tested parameter value:
  plot(mbt)  
  plot(mbt2)
# For the multivariate posterior sample, plotting is
# possible here because the number of tested parameters is 2:
  plot(mbt$posteriorSample)
  A <- matrix(c(1,1,0),1,3)
  mbt3 <- test_parameter(multi_ans, A)
  print(mbt3)
  plot(mbt3)
}
}
% Add one or more standard keywords, see file "KEYWORDS" in the
% R documentation directory.
\keyword{ tests }
