\name{bayesTest}
\alias{bayesTest}
\alias{testBayes}
\alias{simpleBayesTest}
\alias{multipleBayesTest}
\alias{test_parameter.sienaBayesFit}
\alias{test_parameter}
\title{
  Tests for multi_siena results.
}
\description{
  These functions compute tests based on \code{\link{sienaBayesFit}} objects
  resulting from \code{\link{multi_siena}}.
}
\usage{
\method{test_parameter}{sienaBayesFit}(x, tested=NULL, tested_null=0,
                nfirst=x$nwarm+1, probs = c(0.025,0.975), ...)
}
%- maybe also "usage" for other objects documented here.
\arguments{
  \item{x}{A \code{\link{sienaBayesFit}} object,
    resulting from a call to \code{\link{multi_siena}.}}
  \item{tested}{Either \code{NULL}; or a vector with the numbers of the
   parameters to be tested (numbered as in the output
   of \code{test_parameter} with \code{tested=NULL}); or
   a \code{k * p} matrix, for testing \code{k} linear combinations
   given by the rows, where \code{p} is the number of effects in the model
   except the basic rate parameters.}
  \item{tested_null}{The null value to be tested;
     if  \code{tested=NULL} this
     must be a single number (applied to all coordinates),
     else it can be a number
     (applied to all coordinates) or a vector.}
  \item{nfirst}{The first element of the MCMC chain used for calculating
      properties of the chain; this can be the first element for which
      it is assumed that convergence has occurred.}
  \item{probs}{A vector of two numbers between 0 and 1, the credibility limits
  for the credibility intervals.}
  \item{\dots}{Extra arguments, perhaps \code{ndots} (see below).}
}
\details{
 \code{test_parameter.sienaBayesFit} operates in two ways, depending on how
  \code{tested} is given. For \code{tested=NULL}, tests for all
  single parameters are given.
  It is  advisable first to do this, to see the numbers
  that index the \code{tested} keyword;  or its columns, if it is a matrix.\cr
 Note that for the default values of \code{probs} and \code{tested},
 \code{test_parameter.sienaBayesFit} gives information also contained in
 \code{\link{print.sienaBayesFit}}.\cr
 If \code{tested} is a vector, the hypothesis is tested
 that the multivariate parameter
 for the effects defined by \code{tested} is equal to \code{tested_null}.\cr
 If  \code{tested} is a \code{k * p} matrix,
 the tested hypothesis is for the \code{k} linear combinations defined by its
 rows, and the number of columns \code{p} should be equal to the number of
 non-rate effects,  which is the same as the number of effects listed if
 \code{tested=NULL}.\cr
 For the test, distances (for one parameter) or Mahalanobis distances
 (for more than one parameter) of the elements
 of the posterior sample from the posterior mean are calculated,
 and the \code{p}-value is the relative frequency that these are greater than the
 distance between the tested value and the posterior mean.\cr
 The \code{p}-values reported if \code{tested=NULL} are one-sided, and those
 reported if \code{tested} is a vector or matrix are two-sided for \code{k=1},
 and 'all-sided' if \code{k} is larger than 1.\cr
  Print and plot methods are available for the results of the
  multi-parameter test, see \code{\link{print.bayesTest}}.
}
\value{For \code{tested=NULL}, \code{test_parameter.sienaBayesFit}
  produces a data frame containing for the non-rate
 effects their names,
 an indication of whether or not they are varying parameters,
 and test results.
 For each parameter separately, (for the varying parameters) the population
 mean or (for the non-varying parameters) the value is tested.
 The test results are the posterior credibility intervals for the
 probability limits defined by \code{probs},
 and the posterior probabilities of values larger than \code{tested_null}.\cr
 If \code{tested} is a vector or matrix,  \code{test_parameter.sienaBayesFit}
 produces an object of type \code{multipleBayesTest}
 which is a list with values:
 \item{prob}{posterior \code{p}-value}
 \item{chisquared}{test statistic}
  \item{postDistances}{sample from posterior of distances from \code{tested0}}
  \item{nullValue}{input value of \code{tested0}}
  \item{effectNames}{names of effects tested as given in \dots}
  \item{posteriorSample}{sample from posterior of tested effects}
  \cr
  If \dots contains an item  \code{ndigits=r},
  the \code{r} digits are given when representing the limits
   of the credibility intervals for the parameters. Default is \code{ndigits=4}.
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
  test_parameter(multi_ans, probs = c(0.05,0.95))
  (mbt  <- test_parameter(multi_ans, tested=c(2,3)))
  (mbt2 <- test_parameter(multi_ans, tested=c(2,3),
                                     tested_null = c(2,0.6)))
  A <- matrix(c(1,1,0),1,3)
  (mbt3 <- test_parameter(multi_ans, A))
}
}
% Add one or more standard keywords, see file "KEYWORDS" in the
% R documentation directory.
\keyword{ tests }
