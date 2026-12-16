\name{multi_siena}
\alias{multi_siena}
\alias{sienaBayesFit}
\alias{set_algorithm_mcmc}
\alias{multisienaoptions}
\alias{bayes}
\alias{multi_glue}
\concept{estimation}
\title{A function for fitting Bayesian models}
\description{\code{multi_siena} is function to fit hierarchical Bayesian models random effects
  to sienaGroup data objects. It uses the function \code{\link{maxlikec}} for the
  SAOM part, the Bayesian part is performed in R.\cr
  \code{set_algorithm_mcmc} defines the settings of the MCMC algorithm for the
  Bayesian estimation.\cr
  \code{multi_glue} is a function for pasting together two results of \code{multi_siena}
  having the same data set and the same model specification.
}
\usage{
multi_siena(data, effects, 
    control_algo = NULL, control_model = NULL, control_mcmc = NULL,
    priorMu=NULL, priorSigma=NULL, priorDf=NULL, priorKappa=0,
    priorMeanEta=NULL, priorSigEta=NULL,
    priorRatesFromData=2,
    priorSigmaFromPrewarm=FALSE,
    reductionFactor=0.5,
    saveFreq=100,
    storeScores = FALSE,
    storeAll=FALSE, prevAns=NULL, usePrevOnly=TRUE,
    prevBayes=NULL, newProposalFromPrev=(prevBayes$nwarm >= 1),
    silentstart = TRUE,
    nbrNodes=1, clusterType=c("PSOCK", "FORK"),
    getDocumentation=FALSE)
set_algorithm_mcmc(nprewarm=50, nwarm=50, nmain=250, 
    nrunMHBatches=20, nImproveMH=0, 
    targetMHProb=0.25,
    nSampVarying=1, nSampConst=1, nSampRates=0,
    priorPrecFactor=1,
    initgainGlobal=0.1, initgainGroupwise = 0.001, delta=1e-10, 
    initML=FALSE, 
    incidentalBasicRates=FALSE,
    initfgain=0.2, gamma=0.05,
    adsChains=1, adsGamma=NULL, adsGammaRandom=TRUE,
    initialEstimation=c("global", "groups", "none"))
multi_glue(z1, z2, nwarm2=0)
}
\arguments{
  \item{data}{A sienaGroup object as returned by \code{\link{make_group_rsiena}},
    or a siena data object for one group as returned by
    \code{\link{make_data_rsiena}} (see Details).}
  \item{effects}{sienaEffects object as returned by 
                 \code{\link{make_specification}(data)}.
    The effects indicated by its column \code{randomEffects} get
    effects that are varying across the groups.}
  \item{control_model}{Control object for the model,
                       of class \code{\link{sienaModel}}. }
  \item{control_algo}{Control object for the algorithm,
                       of class \code{\link{sienaAlgorithmSettings}}. 
                       Used for the settings of the Metropolis Hastings 
                       algorithm in the likelihood calculations, 
                       and a random seed if required.}
  \item{control_mcmc}{Control object for the MCMC algorithm,
                       of class \code{\link{multisienaoptions}}.
                    Used for the MCMC scheme for the Bayesian estimation.}
  \item{priorMu}{Vector of length equal to the number of randomly varying
     parameters, or \code{NULL}.
     Prior mean of \code{mu} (global population mean for varying parameters);
     default: 0.
     For the basic rate parameters the defaults are data-dependent,
     but if ((\code{priorRatesFromData = 0}) and \code{priorMu=NULL}),
     for these parameters the prior mean will be 2.}
  \item{priorSigma}{Square matrix of dimension equal to length of \code{priorMu},
     or \code{NULL}.
     Prior between-groups population covariance matrix \code{Sigma} 
     for the varying parameters; default: identity matrix.}
  \item{priorDf}{Prior degrees of freedom for \code{Sigma} (global population
    covariance matrix); default: number of randomly varying parameters + 2.}
  \item{priorKappa}{Proportionality constant between prior covariance matrix
    and covariance matrix of prior distribution for \code{mu}; default: 0
    (then the prior for mu is improper, and \code{priorMu} has no effect,
    except for the rate parameters if \code{priorRatesFromData=0}).}
  \item{priorMeanEta}{Vector of length equal to the number of fixed
     parameters, or \code{NULL}.
     Prior mean of \code{eta} (fixed effects); default: 0.}
  \item{priorSigEta}{Vector of length equal to the number of fixed parameters,
     or \code{NULL}. If not \code{NULL}, values that are not \code{NA} are prior
     variances of \code{eta} (fixed effects); these must all be positive.}
  \item{priorRatesFromData}{-1, 0, 1, or 2. Determines the prior distribution
     for the rate parameters.\cr
     -1: all basic rate parameters are fixed; this must correspond to
         \code{effects};\cr
     0: prior is taken from \code{priorMu} and \code{priorSigma};\cr
     1: prior is defined by mean and covariance matrix of estimated 
        rate parameters from initialization phase;\cr
     2: prior is defined by robust estimates for location and multivariate scale
        of estimated rate parameters from initialization phase;
        if the groups have different numbers of periods, 1 is used instead
        (with a warning).}
  \item{priorSigmaFromPrewarm}{Boolean. If \code{TRUE} (and
     \code{priorSigma} is \code{NULL}), the prior scale matrix
     \code{priorSigma} is taken from the pre-warming phase:
     the average over its iterations of the covariance matrix between the
     groups of the varying parameters, multiplied by \code{reductionFactor},
     plus 0.01 for the variances.
     If \code{priorRatesFromData} is 1 or 2, the rate parameters keep the
     prior from the data. Needs at least two groups and
     \code{nprewarm >= 1}; the standard deviations are reported.}
  \item{reductionFactor}{Positive number.
   If \code{priorRatesFromData} = 1 or 2, the prior distribution for the rate
   parameters is the estimated covariance matrix of the estimated rate 
   parameters in the initialization phase multiplied by \code{reductionFactor},
   plus a contribution of 0.01 for the variances.
   For many data sets the default will be OK. If the rate parameters diverge,
   as evidenced by the traceplots of the posterior values,
   then a smaller value is advisable, such as 0.01.
   Has no effect if \code{priorRatesFromData} <= 0.}
  \item{saveFreq}{Integer. If this is larger than 1, the provisional results
    are saved after each multiple of saveFreq iterations in the main phase,
    in a file with name PartialBayesResult.RData (if a file with this name
    exists, it will be overwritten).
    This file contains an object \code{z} of class \code{\link{sienaBayesFit}},
    with the provisional results.
    This is to guard against crashes or power failure.
    It can be used as value for \code{prevBayes} as indicated below.}
  \item{storeScores}{Boolean: whether to store thinned scores.}
  \item{storeAll}{Boolean: whether to store parameters for all MCMC iterations,
      i.e., before thinning. \code{storeAll=TRUE} may lead to producing
      very large objects and is not recommended for usual operation.}
  \item{prevAns}{An object of class "sienaFit" as returned by
      \code{\link{siena}} for the same data set and effects object.
      This then is the result of a multi-group estimation for these data,
      from which scaling information (derivative matrix and standard deviation 
      of the deviations) can be extracted along with the parameters estimates
      which will be used as the initial values, unless
      \code{control_algo} requests the use of standard initial values.\cr
      If \code{prevAns=NULL}, then a multi-group estimation
      using \code{\link{siena}} will be performed as part of the
      initialization. If \code{prevAns} is an object as described,
      estimated with unconditional estimation (\code{cond=FALSE}),
      with 500 or more runs in Phase 3, then
      if \code{usePrevOnly=TRUE} this multi-group estimation will be skipped;
      if \code{usePrevOnly=FALSE} a multi-group estimation still will be
      performed, but starting at the results provided by \code{prevAns};
      if \code{usePrevOnly=TRUE} but with less than 500 runs in Phase 3,
      then the multi-group estimation will be done only for Phase 3
      (skipping Phases 1 and 2).\cr
      \code{prevAns} can also be a list of "sienaFit" objects, one for each
      group (in the order of the groups in \code{data}), estimated for
      the groups separately; then \code{initialEstimation = "groups"} is
      used with these results instead of new groupwise estimations
      (see \code{initialEstimation}).
      Effects are matched by dependent variable, short name, type and
      interaction variables, the rates by dependent variable and period;
      effects that are not estimated in a result are treated as not
      estimated in that group.}
  \item{usePrevOnly}{Boolean: see immediately above.}
  \item{prevBayes}{An object of class \code{sienaBayesFit} as returned by 
      function \code{multi_siena}, on which the current function will continue.
      For example, the object \code{z} contained in the intermediate saved 
      result \code{PartialBayesResult.RData} as mentioned above.
      Initialization and warming phases are skipped. \cr
      If these are given, the values of \code{nrunMHBatches},
      \code{nSampVarying}, \code{nSampConst}, and \code{nSampRates} supersede
      those in \code{prevBayes}.
      If these are given, the values of \code{prevAns}, \code{nwarm},
      \code{incidentalBasicRates}, \code{priorRatesFromData}, and the prior
      distributions are disregarded.\cr
      A new set of \code{nmain} iterations in the main phase are done.
      All further relevant parameters of the function call should be identical.
      This is not completely checked, so errors
      may occur if this is not the case.}
  \item{newProposalFromPrev}{Boolean, has consequences only when
      \code{prevBayes} is given: whether to use a robust estimate of the
      covariance matrix of parameters in \code{prevBayes} to define a new
      proposal distribution.  Else the proposal distribution is the same
      as in the \code{prevBayes} object.}
  \item{silentstart}{Boolean: whether to suppress most information
      to the console during the calculation of initial values.}
  \item{nbrNodes}{Number of threads to be used. With \code{nbrNodes >= 2}
      the groups and periods of the MCMC steps (the Metropolis-Hastings
      steps for the chains, and the log likelihoods of the chains) are
      computed in \code{nbrNodes} threads within the R process, as is the
      initial multi-group estimation (see \code{\link{siena}}).
      Using more threads than the number of periods summed over the groups
      gives no further gain.
      The results are reproducible for a given seed, and do not depend on
      the number of threads, but they differ from those for
      \code{nbrNodes = 1}, because other random numbers are used.}
   \item{clusterType}{Not used any more (kept for compatibility).}
   \item{getDocumentation}{Flag to allow documentation of internal
      functions, not for use by users.}
  \item{nprewarm}{Number of iterations in the pre-warm-up phase,
    before \code{improveMH}.}
  \item{nwarm}{Number of iterations in the warm-up phase, at least 0.
    Used only if \code{prevBayes} is \code{NULL}. The draws of its first
    half give new proposal covariance matrices; with \code{nwarm = 0} the
    proposals of the pre-warming phase and \code{improveMH} are used, as
    with \code{prevBayes}.}
  \item{nmain}{Number of iterations in the main phase; at least 5
     (an error otherwise). The main phase has three parts, which end after
     about \code{nmain/5}, \code{4*nmain/5} and \code{nmain} iterations.}
  \item{nrunMHBatches}{Integer: thinning ratio in MCMC process;
     but thinning at the lowest level is further determined by parameter
     \code{mult} in \code{control_algo},
     see \code{\link{set_algorithm}}. Should be even.}
  \item{nImproveMH}{Number of iterations per \code{improveMH} step.
        If \code{nImproveMH=0} (the default), no \code{improveMH} steps at
        all: the scale factors of the proposal distributions are then
        adapted during the pre-warming and warming phases (see Details).
        With \code{nImproveMH > 0} the \code{improveMH} steps are done
        as well, and their scale factors are used in the main phase.}
  \item{targetMHProb}{Desired proportion of acceptances in MH steps.
       This can be one number, or a vector of two numbers. In the latter case,
       the first number applies to the MH steps per group (for each group),
       the second to the MH steps for the constant parameters ("\code{eta}").}
  \item{nSampVarying}{Number of samples of varying parameters
        for each chain sample.}
  \item{nSampConst}{Number of samples of constant parameters ("\code{eta}")
        for each chain sample.}
  \item{nSampRates}{Number of extra samples of basic rate parameters
        for each chain sample.}
  \item{priorPrecFactor}{Should be a number between 0 and 1 (bounds included).
    It determines the influence of the prior on the initial estimate.
    The initial estimate is the weighted mean of the initial MoM
    estimations and the prior parameters, weighted according to their precision;
    in this linear combination, the precision of the prior
    is multiplied by \code{priorPrecFactor}, so that for the value 0,
    the initial estimate is taken just from the initial MoM estimations.}
  \item{initgainGlobal}{Step sizes in initial searches for good parameter values
    across the groups.}
  \item{initgainGroupwise}{Step sizes in initial searches for good parameter
    values by group; can be up to 0.1 for larger networks,
    0 for very small networks.}
  \item{delta}{When the global population covariance matrix becomes
    non-positive definite (i.e., has one or more negative correlations)
    during iterations, it is changed so that
   all eigenvalues are at least delta.}
  \item{initML}{Boolean, whether to use maximum likelihood estimation for the
     groupwise initial estimation.}
  \item{incidentalBasicRates}{Boolean. If this is \code{TRUE}, the basic rate
    parameters are defined specifically for each group, and estimated
    using a Robbins Monro algorithm; if \code{FALSE}, they have a
    common prior for all groups.}
  \item{initfgain}{Positive number, used only for incidentalBasicRates:
    the gain factor in the Robbins Monro algorithm is \code{initfgain} during
    warming and Phase 1, and
    \code{initfgain * ((iteration number after Phase 1)^(-gamma))} after that.}
  \item{gamma}{Positive number, used only for incidentalBasicRates:
    see \code{initfgain}.}
  \item{adsChains}{Integer: 1 (the default) for the usual algorithm, or the
    number (at least 4) of chains of the population for adaptive direction
    sampling, see Details. Not available with
    \code{incidentalBasicRates}, \code{priorRatesFromData < 0} or
    \code{storeScores}.}
  \item{adsGamma}{\code{NULL} or a positive number: the factor \code{gamma}
    of the differential evolution proposals of adaptive direction sampling.
    \code{NULL} gives \code{2.38/sqrt(2*d)}, with \code{d} the number of
    parameters proposed together (the varying parameters of a group, or the
    fixed parameters), the value of ter Braak (2006), as the start value:
    during the warming phase this is multiplied by a factor that is adapted
    (as in Bergm) so that the proportion of accepted proposals approaches
    \code{targetMHProb}; the factor is fixed in the main phase.
    The acceptance depends not only on \code{gamma} but also on how far the
    chains are from the stationary region (far apart chains give long steps).
    A number gives a fixed \code{gamma}, not adapted.}
  \item{adsGammaRandom}{Boolean: if \code{TRUE}, \code{gamma} is drawn for
    every proposal from the uniform distribution between 0.5 and 1.5 times
    the value given by \code{adsGamma}; if \code{FALSE}, it is fixed.
    In a comparison (6 groups of 25 actors, 4 chains, 3 seeds) the two gave
    similar results; the random \code{gamma} varied less between seeds.}
  \item{initialEstimation}{How the starting values are found.\cr
    \code{"global"} (the default): a method of moments estimation by
    \code{\link{siena}} for all groups together (or \code{prevAns}),
    followed by a short estimation for each group of the varying parameters.\cr
    \code{"groups"}: a method of moments estimation by \code{\link{siena}}
    for each group separately, of all parameters (or the results in a list
    given as \code{prevAns}). The non-varying parameters start at the mean
    of the groupwise estimates; the varying parameters of each group at
    its own estimate, \code{mu} at their mean and \code{Sigma} at their
    covariance matrix between the groups (plus 0.01 for the variances).
    A table of the means and standard deviations between the groups of the
    groupwise estimates is reported; the estimates and standard errors are
    in the component \code{groupEstimates} of the result.
    Effects of variables that are constant within each group (group-level
    effects, for example \code{egoX} of a group characteristic) cannot be
    estimated within a group: they are fixed at 0 in the groupwise
    estimations, and start at the coefficient of the regression of the
    groupwise density (for behavior: linear shape) estimates on the
    values of the group-level variables (for a dummy variable: the
    difference between the mean densities of the two kinds of groups);
    the densities of the groups are corrected for these.\cr
    \code{"none"}: no method of moments estimation at all, a purely
    Bayesian estimation. The parameters start at the initial values in
    \code{effects} (such as given by \code{\link{make_specification}}),
    the proposal distributions with standard deviations 0.1
    (for the rates: 0.1 times the rate); the scale factors and the
    proposal covariance matrices are adapted during the pre-warming
    and warming phases, which therefore should not be too short.
    This is faster to start, but the warming takes longer.}
   \item{z1}{\code{sienaBayes} object.}
   \item{z2}{\code{sienaBayes} object with the same data and model specification
      as \code{z1}.}
   \item{nwarm2}{Number of warming iterations in \code{z2}; the first
      \code{nwarm2} iterations of \code{z2} will be left out of the
      combined object.}
}
\details{
  The function \code{multi_siena} is for Bayesian estimation of one group or
  of multiple groups all having the same number of waves and the same
  model specification.
  It wraps Bayesian sampling of parameters around calls to
  \code{\link{maxlikec}}.  The RSiena manual has a lot of information. \cr
  Effects can be randomly varying between groups, or global (i.e., constant
  across groups).  This is indicated by the keyword \code{random} in the
  call of \code{\link{set_effect}}, and reported when using the
  keyword \code{includeRandoms} in \code{\link{print.sienaEffects}}.\cr
  For the groupwise parameters normal distributions are assumed with conjugate
  priors.
  The conjugate prior is an inverse Wishart distribution for the covariance
  matrix \code{Sigma}, with parameters \code{Lambda^{-1}} and \code{priorDf},
  where \code{Lambda = priorDf*priorSigma};
  and, if \code{priorKappa > 0}, conditional on \code{Sigma},
  for the expected value a multivariate normal with
  mean \code{priorMu} and covariance matrix \code{Sigma/priorKappa};
  if \code{priorKappa = 0}, the expected value has an improper prior.\cr
  For the fixed parameters, if \code{priorSigEta=NULL}, the improper constant
  prior is used.
  Else, for the components of \code{eta} (fixed effects parameter) for which
  \code{priorEta} is \code{NA},
  the improper constant prior is used, and for other components,
  independent normal priors with mean 0 and variances given by \code{priorEta}.
  \cr
  Recommendation: use the normal prior only for effects of group-level
  variables.  If a non-zero prior mean is desired, transform the
  group-level variable.  \cr
  The required dimensions of the prior parameters \code{priorSigEta},
  \code{priorMu} and \code{priorSigma} depend on the number of groupwise varying
  parameters and are given in the output for \code{\link{print.sienaEffects}}
  when using the keyword \code{includeRandoms} .
  \code{\link{get_priors}} returns all prior arguments for an effects object,
  with these dimensions, every element named after its effect, and the
  default values; they can be changed by name.\cr
  If \code{priorRatesFromData} is 1 or 2,
  the prior distribution for the basic rate parameters is determined
  in a data-dependent way.  For the non-varying parameters,
  a flat prior is assumed. \cr
  The groups may have different numbers of periods. The groupwise
  parameter vector, of which \code{mu} and \code{Sigma} are the expected
  value and covariance matrix, then has the basic rate parameters of the
  largest number of periods (period \eqn{k} of a group is matched to period
  \eqn{k} of the others); the reference group is the first group with this
  number of periods, and its effect names are used in the output.
  For a group with fewer periods, the rate parameters of the periods it does
  not have are latent: they are drawn in each iteration from their
  conditional normal distribution given the group's other parameters,
  \code{mu} and \code{Sigma}, and have no likelihood, so they do not change
  the posterior distribution of the other parameters; they are stored as
  \code{NA} in \code{ThinParameters}. With \code{priorRatesFromData = 1},
  the prior mean and covariance of each rate parameter are computed from the
  groups that have its period. \cr
  If \code{data} is one siena data object (one group), there is no variation
  between groups: there are no \code{mu}, \code{Sigma} and \code{eta}, and
  all estimated parameters (whether \code{random} or not) are sampled
  together. \code{priorMu} and \code{priorSigma} are then the mean and
  covariance matrix of the normal prior of the parameters themselves;
  their length and dimension are the number of estimated parameters,
  the basic rate parameters included. With \code{priorRatesFromData} 1 or 2
  (default), the prior of the basic rate parameters is replaced by a normal
  distribution centered at their initial (method of moments) estimates,
  with variance 4 times their squared standard errors, independent of the
  other parameters.
  \code{priorDf}, \code{priorKappa}, \code{priorMeanEta} and
  \code{priorSigEta} are not used. The posterior draws of the parameters
  are in \code{ThinParameters} and in \code{ThinPosteriorMu};
  \code{print}, \code{summary}, \code{\link{shortBayesResults}} and
  \code{\link{extract_posteriorMeans}} give the results of the group,
  without between-group standard deviations;
  \code{\link{plotPostMeansMDS}} needs two or more groups. \cr
  The procedure consists of three parts: initialization, warming,
  main phase.\cr
  In the initialization phase, initial parameter values and the proposal
  covariance matrix for Metropolis-Hastings steps for groupwise parameters
  are obtained from, first, Method of Moments estimation of a parameter vector
  assumed to be the same across the groups (in a multi-group estimation);
  replacing this estimate by a precision-weighted mean of this estimate
  and the prior mean;
  followed by one subphase of the Robbins-Monro algorithm for Method of
  Moments estimates for the groups separately, starting from the overall
  estimate, with step size \code{initgain}.
  This is skipped if \code{initgain=0}.\cr
  If you wish not to have an effect of the prior on the initial parameter
  values, use \code{priorPrecFactor=0}.\cr
  If the \code{prevBayes} object is supplied, this initialization phase is
  skipped, and if \code{newProposalFromPrev} the proposal covariance matrices
  are calculated from the simulated chains in this object.\cr
  From this basis, \code{nprewarm} Metropolis Hastings steps are taken;
  however, if no acceptances occur in two consecutive steps, the prewarming
  phase is ended.
  During the pre-warming and warming phases the scale factors of the
  proposal distributions (per group, for \code{eta}, and for the joint
  shift described below) are adapted after every iteration
  (Robbins-Monro steps on the log scale, with gains decreasing as
  \code{1/(n+1)^0.6}) so that the proportion of accepted MH proposals
  approaches \code{targetMHProb}. The draws of the first half of the
  warming phase give new proposal covariance matrices (as in the adaptive
  Metropolis algorithm of Haario et al., 2001, combined with the earlier
  ones with weight decreasing in the number of draws), with scale factors
  restarted at \code{2.38^2/d}; the second half adapts these further.
  In the main phase the proposal distributions are fixed.
  If \code{nImproveMH > 0}, the proposal covariance matrices are also
  scaled by the function '\code{improveMH}' after the pre-warming and after
  the warming phase, as before, and its scale factors are used.\cr
  The basic rate parameters are proposed on the log scale (the random walk
  is on the log of the rates, with the Jacobian in the acceptance
  probability), so that they stay positive and their steps are relative to
  their size. The proposals are drawn with Cholesky factors of the proposal
  covariance matrices, which are computed once when these change.\cr
  If there are randomly varying parameters, every iteration has also a
  joint shift: the same normal change is added to \code{mu} and to the
  varying parameters of all groups, so that the group-level values and
  their mean move together, which the separate updates do only slowly when
  the groupwise parameters are strongly determined by \code{mu}.\cr
  If the \code{prevBayes} object is supplied, the warming phase is skipped.
  \cr
  Finally \code{nmain} repeats of \code{nrunMHBatches} are performed of a
  number of MH steps sampling chains, plus \code{nSampVarying} MH steps
  sampling the varying parameters ('\code{theta_j}') plus \code{nSampConst}
  MH steps sampling the non-varying parameters ('\code{eta}') plus one Gibbs
  step sampling the global mean and covariance matrix of the varying parameters
  ('\code{mu}' and '\code{Sigma}').
  In the warming as well as the final phase, the number of MH steps
  within each run is determined by parameter \code{mult}
  ("multiplication factor") in the algorithm object \code{control_algo}.

  The function is time-consuming.  When starting to use it, it is advisable
  to start with low values of \code{nmain} to explore computing time.\cr
  Initialisation is an important part, and will be shorter if \code{prevAns}
  is given.  If an earlier \code{sienaBayes} object is available for
  this data specification (which may differ in which effects are specified
  as being random), then if the name of this object is \code{zz}
  it will be possible to use \code{prevAns=zz$initialResults}.

  Adaptive direction sampling (\code{adsChains = K >= 4}, as in package
  Bergm): after the pre-warming phase the estimation continues with a
  population of \code{K} chains, each with its own parameters and its own
  chains of the SAOM likelihood (augmented data), started from
  somewhat overdispersed values: normal perturbations with the covariance
  matrices of the random walk proposals as tuned so far, about one
  posterior standard deviation (\code{adsStartThetaMat} has them).
  In every iteration each chain makes the usual steps, and then a
  differential evolution proposal (ter Braak, 2006) for the varying
  parameters of every group and one for the fixed parameters:
  \code{theta + gamma*(theta_a - theta_b) + e}, where \code{theta_a} and
  \code{theta_b} are the current values of two other chains, taken from the
  other half of the population (the halves are updated in turn), and
  \code{e} is a small normal perturbation.
  Thus the proposals follow the shape of the posterior as the population
  shows it. Every chain is a Markov chain for the posterior distribution,
  so that the chains can be compared to judge convergence, e.g. by R-hat.
  The computing time is about \code{K} times that of the usual algorithm,
  apart from the initialization, which is done only once.
  The SAOM chains (augmented data) of all chains of the population are
  simulated in one call; with \code{nbrNodes >= 2} the groups and periods of
  all chains share the threads.
  The results \code{ThinParameters}, \code{ThinPosteriorMu},
  \code{ThinPosteriorEta}, \code{ThinPosteriorSigma} and
  \code{ThinBayesAcceptances} are those of all chains together: the
  warming iterations of the first chain, followed by the main phase of the
  first chain, then of the second chain, and so on; \code{nmain} is then
  \code{K} times the \code{nmain} of each chain (\code{adsNmainPerChain}).
  So posterior means, standard deviations and quantiles are over all
  iterations of all chains. (Plots of these components against the
  iteration number show the chains one after the other.)
  With \code{prevBayes}, the chains of an earlier population continue from
  their final states (\code{adsFinalStates}) with its factors of
  \code{gamma}; further chains start from the final state of
  \code{prevBayes} plus a normal perturbation with the covariance matrix of
  its posterior draws of the main phase, and if there are no factors of
  \code{gamma} to take over, these are adapted during 5 iterations that are
  not stored.
  \code{storeAll} stores the results of the first chain only.
  The components \code{adsThinParameters},
  \code{adsThinPosteriorMu}, \code{adsThinPosteriorEta},
  \code{adsThinPosteriorSigma} have those of all chains (last dimension),
  and \code{adsAccepts} (chains by groups and the fixed parameters) the
  numbers of accepted differential evolution proposals out of
  \code{adsProposals}; \code{adsThinAcceptance} has the proportions accepted
  in each iteration (varying and fixed parameters), and
  \code{adsGammaFactor} the adapted factors of \code{gamma}.

  When the procedure seems to diverge, and for very small groups, it is
  advisable to use smaller values of the parameters \code{initgainGlobal}
  and \code{initgainGroupwise}.

  \code{multi_glue(z1,z2)} combines two existing \code{sienaBayesFit} objects
  with the same data and model specifications (this is not entirely
  checked) into one by putting \code{z2} after \code{z1}.
  This is intended to be used when \code{z2} was produced
  by calling \code{multi_siena} with \code{prevBayes=z1}.

  For the function \code{\link{print.sienaEffects}}, the options
  \code{includeRandoms=TRUE} and \code{dropRates=TRUE} are meant to be useful
  especially for effects objects used for \code{multi_siena}.
}
\value{
  \code{set_algorithm_mcmc} produces an object of class \code{multisienaoptions}, 
  which is a list of the MCMC options given.\cr
  \code{multi_siena} as well as \code{multi_glue} return an object of class
  \code{sienaBayesFit}. This is a list containing, among other things:
  \item{priorMu}{prior global population mean (not quite the same
  as corresponding input parameter)}
  \item{priorSigma}{prior global between-groups population covariance matrix
  (not quite the same as corresponding input parameter)}
  \item{priorKappa}{proportionality constant between prior covariance matrix
                and covariance matrix of prior distribution for the mean}
  \item{priorDf}{prior degrees of freedom for covariance matrix}
  \item{nmain}{Number of iterations used in the main phase, as given
     in the call of \code{multi_siena}; with \code{adsChains = K > 1} this
     times \code{K} (the chains are stacked)}
  \item{nwarm}{Number of iterations used in the warm-up phase, as given
     in the call of \code{multi_siena}; 0 if \code{prevBayes} was used.
     The value of \code{nwarm} is used in other
     functions such as \code{\link{print.sienaBayesFit}},
     and when the object is used for \code{multi_siena} as a
     \code{prevBayes} parameter with \code{newProposalFromPrev=TRUE}.
     If it was deemed that converge begins later (or earlier) than
     the value of \code{nwarm}, this value can be changed for further
     use of the object produced by \code{multi_siena}.}
  \item{effectName}{array of names of effects included in the model}
  \item{f$groupNames}{array of names of groups included in the model}
  \item{initialResults}{sienaFit object: result of initial MoM estimation
  under the assumption of same parameters across groups; with
  \code{initialEstimation} \code{"groups"} or \code{"none"} a list with
  the starting values (\code{theta}) and \code{requestedEffects}}
  \item{groupEstimates}{only with \code{initialEstimation = "groups"}:
    a list with matrices \code{theta} and \code{se} (groups by parameters:
    the rates by dependent variable and period, then the other effects) of
    the groupwise estimates and their standard errors (\code{NA} if not
    estimated in the group), \code{summary}, a data frame with their
    means and standard deviations between the groups, and (if there are
    any) \code{groupLevel}, the starting values of the group-level effects}
  \item{ThinParameters}{array of dimensions (\code{nwarm+nmain} iterations
    by groups by parameters): sampled groupwise parameters}
  \item{ThinPosteriorMu}{array of dimensions (\code{nwarm+nmain} iterations
    by parameters): sampled global means of varying parameters}
  \item{ThinPosteriorEta}{array of dimensions (\code{nwarm+nmain} iterations
    by fixed parameters): sampled fixed parameters}
  \item{ThinPosteriorSigma}{array of dimensions (\code{nwarm+nmain} iterations
    by parameters by parameters): sampled global covariance matrix
    of varying parameters}
  \item{ThinnedScores}{if \code{storeScores=TRUE}: array of dimensions
   (\code{nwarm+nmain} iterations by non-rate parameters): sampled scores}
  \item{nrunMH}{vector (by groups * waves) of number of MH steps in the
   innermost loop of the likelihood simulations of the SAOM;
   this is a data-dependent multiple of the value of \code{mult}
   set in \code{\link{sienaAlgorithmCreate}}}
  \item{ThinBayesAcceptances}{matrix of number of acceptances
   in the \code{nrunMHBatches} MH steps in each iteration,
   and summed over dependent variables,
   for each group and (duplicated) for the vector of fixed effects}
  \item{acceptances}{if \code{storeAll=TRUE}: matrix of booleans:
   whether the corresponding change to the parameters was accepted
   in each step, by group}
  \item{MHacceptances}{if \code{storeAll=TRUE}:
   array of acceptances of the MH steps, by step type and group
   but summed over dependent variables}
  \item{MHrejections}{if \code{storeAll=TRUE}:
   array of rejections of the MH steps}
  \item{MHproportions}{if \code{storeAll=TRUE}:
   array of proportions of the MH steps accepted}
  \item{adsThinParameters, adsThinPosteriorMu, adsThinPosteriorEta,
   adsThinPosteriorSigma, adsThinBayesAcceptances}{if \code{adsChains > 1}:
   as \code{ThinParameters}, ..., for each chain separately (one more
   dimension, the chains; \code{adsNmainPerChain} main iterations)}
  \item{adsFinalStates}{if \code{adsChains > 1}: list of the final
   \code{thetaMat}, \code{muTemp} and \code{SigmaTemp} of every chain, used
   when the object is used as \code{prevBayes}}
  \item{adsAccepts, adsProposals}{if \code{adsChains > 1}: numbers of
   accepted differential evolution proposals by chain, for each group and
   for the fixed parameters (last column), and the number of proposals}
  \item{adsThinAcceptance, adsGammaFactor}{if \code{adsChains > 1}:
   proportions of accepted differential evolution proposals per iteration
   (varying parameters, fixed parameters), and the factors of \code{gamma}
   after the warming phase}
}
\references{See \url{http://www.stats.ox.ac.uk/~snijders/siena/}

  Haario, H., E. Saksman, and J. Tamminen (2001).
  An adaptive Metropolis algorithm.
  \emph{Bernoulli}, 7, 223-242.

  Koskinen, J.H. and T.A.B. Snijders (2007).
  Bayesian inference for dynamic social network data.
  \emph{Journal of Statistical Planning and Inference}, 13, 3930-3938.

  Koskinen, J.H. and T.A.B. Snijders (2023).
  Multilevel Longitudinal Analysis of Social Networks.
  Journal of the Royal Statistical Society, Series A, 186, 376-400,
  \doi{10.1093/jrsssa/qnac009}

  ter Braak, C.J.F. (2006).
  A Markov chain Monte Carlo version of the genetic algorithm Differential
  Evolution: easy Bayesian computing for real parameter spaces.
  \emph{Statistics and Computing}, 16, 239-249.

  Vehtari, A., A. Gelman, D. Simpson, B. Carpenter, and P.-C. Buerkner
  (2021). Rank-normalization, folding, and localization: an improved
  R-hat for assessing convergence of MCMC.
  \emph{Bayesian Analysis}, 16, 667-718.
}
\author{Ruth Ripley, Johan Koskinen, Tom Snijders }
\seealso{\code{\link{get_priors}}, \code{\link{extract_sienaBayesFit}},
   \code{\link{plotPostMeansMDS}}, \code{\link{smallNetworks}}\cr
  There are print and summary methods for sienaBayesFit objects, see
  \code{\link{print.sienaBayesFit}}.}
\examples{
# Construct a list of Siena data sets of smallNetworks
# together with group-level variable "num", the rank number in 1:8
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
eff.p <- set_effect(eff.p, transTrip, random=TRUE)
eff.p <- set_effect(eff.p, egoX, covar1="num")
eff.p <- set_interaction(eff.p, list(egoX, recip), covar1=c("num", ""))
eff.p <- set_interaction(eff.p, list(egoX, transTrip), covar1=c("num", ""))
print(eff.p, includeRandoms=TRUE, dropRates=TRUE)
alg_ml <- set_algorithm_saom(prML=2, seed=531)
# Prior distribution; for rho it does not matter
# (because priorRatesFromData=2)
Mu <- c(1,-1,0.5,0.2)
Sig <- matrix(0,4,4)
diag(Sig) <- 0.09
# Just for example, the numbers of runs indicated are way too low:
alg_mcmc <- set_algorithm_mcmc(nprewarm=10, nwarm=25, nmain=100, 
       nrunMHBatches=10, initgainGroupwise=0)
\dontrun{
# Estimate: 
(multi_ans <- multi_siena(data=multiData, effects=eff.p, 
       control_algo=alg_ml, control_mcmc=alg_mcmc, 
       priorMu=Mu, priorSigma=Sig, priorKappa=0.09,
       reductionFactor=0.1,
       silentstart=FALSE, saveFreq=0))
}
}
\keyword{models}
