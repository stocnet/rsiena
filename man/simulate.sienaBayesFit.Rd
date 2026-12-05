\name{simulate.sienaBayesFit}
\alias{simulate}
\alias{simulate.sienaBayesFit}
\title{
  Forward simulation of data sets from multi_siena results
}
\description{
  This function performs forward simulations of
  \code{\link{sienaBayesFit}} results to be used, e.g.,
  for assessing goodness of fit.\cr
  Such simulations are intended to be a sample
  from the posterior predictive distribution.
}
\usage{
  \method{simulate}{sienaBayesFit}(object, nsim = 1, seed = NULL, data, 
                groups=seq_along(data), nstart=object$nwarm, nbrNodes=1, ...)}
\arguments{
  \item{object}{A \code{\link{sienaBayesFit}} object.}
  \item{nsim}{Integer: number of simulations to make.}
  \item{seed}{Integer: random number seed. If \code{NULL}, 
    a random interger will be chosen.}
  \item{data}{The \code{\link{sienaGroup}} data set corresponding to \code{object}.}
  \item{groups}{Vector of integers, indicating desired group numbers.}
  \item{nstart}{The first iteration in \code{object},
     starting from which parameter values will be used.}
  \item{nbrNodes}{Number of parallel processes to use.}
  \item{...}{ Other arguments; currently not used.}
}
\details{
 This function takes groupwise simulated parameter values from \code{object}
 for the groups in \code{groups}, and simulates data for these groups
 for the sequence of these parameters.
 This is done by running \code{\link{siena}} with \code{returnDeps=TRUE},
 using an algorithm object set in \code{\link{set_algorithm_saom}} 
 with the parameters simulated in \code{object}as \code{thetaValues},
 and further \code{nsub=0, simOnly=TRUE}.\cr
 Works only if there are no interactions between three effects;
 and only one dependent network or behavior variable.
}
\value{List of \code{\link{sienaFit}} objects, produced using only Phase 3 of
     \code{\link{siena}},
     containing a sample from the posterior predictive distribution.\cr
     The simulated dependent variables are in the component \code{sims}
     of the objects produced by \code{simulate}.\cr
     See the help page for \code{\link{siena}} for
     the structure of the simulated dependent variables.
  }
\author{Tom Snijders}
\seealso{\code{\link{multi_siena}}}
\examples{
  mData <- list()
  for (i in 1:8){
    net <- as_dependent_rsiena(array(c(smallNetworks[[1]],smallNetworks[[i+1]]),
                            dim=c(5,5,2)), allowOnly=FALSE)
    num <- as_covariate_rsiena(rep(i,5), warn=FALSE)
    mData[[i]] <- make_data_rsiena(net,num)
  }
# Construct the multigroup dataset:
  (multiData <- make_group_rsiena(mData))
# specify model
  eff.p <- make_specification(multiData)
  eff.p <- set_effect(eff.p, density, random=TRUE)
  eff.p <- set_effect(eff.p, recip, random=TRUE)
  print(eff.p, includeRandoms=TRUE, dropRates=TRUE)
  alg.ml <- set_algorithm_saom(prML=2, seed=531)    
  Mu <- c(1,-1,0.5)
  Sig <- matrix(0,3,3)
  diag(Sig) <- 0.25  
  alg_mcmc <- set_algorithm_mcmc(nprewarm=5, nwarm=10, nmain=50, 
       initgainGroupwise=0, nrunMHBatches=2, nImproveMH=0)   
# Estimate: (warning: the settings of the algorithm are not realistic)
(multi_ans <- multi_siena(data=multiData, effects=eff.p, 
       control_algo=alg.ml, control_mcmc=alg_mcmc, 
       priorMu=Mu, priorSigma=Sig, priorKappa=0.09,
       reductionFactor=0.1,
       silentstart=TRUE, saveFreq=0))
  (pred.post <- simulate(multi_ans, data=multiData, nsim=5, seed=321))
  length(pred.post[[1]]$sims) # set by nsim in call of simulate
# pred.post[[g]]$sims contains the simulated networks for group g as edge lists:
  pred.post[[1]]$sims[[5]]
}
% Add one or more standard keywords, see file "KEYWORDS" in the
% R documentation directory.
\keyword{ methods }
