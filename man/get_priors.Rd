\name{get_priors}
\alias{get_priors}
\title{Prior arguments of multi_siena, named and with their defaults}
\description{
  Returns the prior arguments of \code{\link{multi_siena}} for a given
  effects object: a list with one element per argument, each with the
  dimensions that \code{multi_siena} requires for this model and with every
  element named after its effect, filled with the default values.
  Change the elements by name and pass the list to \code{multi_siena}.
}
\usage{
get_priors(effects, incidentalBasicRates = FALSE)
}
\arguments{
  \item{effects}{The effects object (from \code{\link{make_specification}}
    or \code{\link{getEffects}}) that will be given to \code{multi_siena},
    with the randomly varying effects (\code{random=TRUE}) and fixed
    effects (\code{fix=TRUE}) already set.}
  \item{incidentalBasicRates}{As in \code{\link{set_algorithm_mcmc}}; if
    \code{TRUE}, the basic rate parameters are not part of \code{priorMu}
    and \code{priorSigma}.}
}
\details{
  Which prior goes where:
  \itemize{
    \item \code{priorMu} and \code{priorSigma} are for the randomly varying
      parameters: the basic rate parameters (unless they are fixed or
      \code{incidentalBasicRates=TRUE}) and the included effects with
      \code{random=TRUE}, in the order of the effects object.
      With groups that have different numbers of periods, the rates are
      those of the group with the most periods (see \code{multi_siena}).
    \item \code{priorMeanEta} and \code{priorSigEta} are for the parameters
      that are the same in all groups: the included non-rate effects with
      \code{random=FALSE}.
    \item Effects with \code{fix=TRUE} are not estimated and have no prior.
    \item For the effects object of one group (Bayesian estimation for one
      group, see \code{multi_siena}), all estimated effects are in
      \code{priorMu} and \code{priorSigma}, whatever \code{random} is, and
      \code{priorMeanEta} and \code{priorSigEta} are empty.
  }
  Names: dependent variable, short name, the covariates or variables
  (\code{interaction1}, \code{interaction2}) if any, the effect parameter
  (\code{parm}) if it is not 0, and the type if it is not \code{eval},
  separated by dots, e.g. \code{"friendship.transTrip"},
  \code{"friendship.egoX.sex"}, \code{"friendship.recip.endow"},
  \code{"drinking.avAlt.friendship"}. Interactions are named by their
  components joined by \code{":"}, e.g. \code{"friendship.egoX.sex:recip"}.
  Basic rate parameters are named \code{"friendship.Rate.period1"}, etc.

  The default values are those that \code{multi_siena} uses when the
  argument is not given, so passing the list unchanged gives the same
  estimation as leaving the prior arguments out:
  \code{priorMu} 0 (2 for the basic rates), \code{priorSigma} the identity
  matrix, \code{priorDf} the number of randomly varying parameters + 2,
  \code{priorKappa} 0 (an improper prior for \code{mu}),
  \code{priorMeanEta} 0, and \code{priorSigEta} \code{NA} (the improper
  constant prior; give a positive variance for the effects that should have
  a normal prior).

  The rate entries of \code{priorMu} and \code{priorSigma} are used only if
  \code{priorRatesFromData = 0}; with the default 2 (or 1) they are replaced
  by values computed from the data. The list therefore also contains
  \code{priorRatesFromData} (2, or -1 if the basic rates are fixed).
  Also, \code{priorMu} has an effect only if \code{priorKappa > 0}, apart
  from the rates with \code{priorRatesFromData = 0}.
}
\value{
  A named list with elements \code{priorMu} (named vector),
  \code{priorSigma} (matrix with row and column names), \code{priorDf},
  \code{priorKappa}, \code{priorMeanEta} and \code{priorSigEta} (named
  vectors), and \code{priorRatesFromData}: the names of the corresponding
  arguments of \code{\link{multi_siena}}.
}
\author{Robert Krause}
\seealso{\code{\link{multi_siena}}, \code{\link{print.sienaEffects}} (with
  \code{includeRandoms=TRUE})}
\examples{
mData <- list()
for (i in 1:8){
    net <- as_dependent_rsiena(array(c(smallNetworks[[1]],smallNetworks[[i+1]]),
                            dim=c(5,5,2)), allowOnly=FALSE)
    num <- as_covariate_rsiena(rep(i,5), warn=FALSE)
    mData[[i]] <- make_data_rsiena(net,num)
}
multiData <- make_group_rsiena(mData)
eff.p <- make_specification(multiData)
eff.p <- set_effect(eff.p, density, random=TRUE)
eff.p <- set_effect(eff.p, recip, random=TRUE)
eff.p <- set_effect(eff.p, transTrip, random=TRUE)
eff.p <- set_effect(eff.p, egoX, covar1="num")
eff.p <- set_interaction(eff.p, list(egoX, recip), covar1=c("num", ""))
priors <- get_priors(eff.p)
priors
# change by name
priors$priorMu["net.density"] <- -1
diag(priors$priorSigma)[c("net.density", "net.recip")] <- 0.09
priors$priorKappa <- 0.09
priors$priorSigEta["net.egoX.num"] <- 1
\dontrun{
alg_mcmc <- set_algorithm_mcmc(nprewarm=10, nwarm=25, nmain=100,
       nrunMHBatches=10, initgainGroupwise=0)
multi_ans <- do.call(multi_siena, c(list(data=multiData, effects=eff.p,
       control_algo=set_algorithm_saom(prML=2, seed=531),
       control_mcmc=alg_mcmc, saveFreq=0), priors))
}
}
\keyword{models}
