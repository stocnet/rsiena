# Function to estimate parameters in a Siena model

Estimates parameters in a Siena model using Method of Moments, based on
direct simulation, conditional or otherwise; or using Generalized Method
of Moments; or using Maximum Likelihood by MCMC simulation. Estimation
is done using a Robbins-Monro algorithm.  
`siena()` and `siena07()` perform the same estimation. The first of
these is preferred, the other is kept for backward compatibility.

## Usage

``` r
siena(data=NULL, effects=NULL,
        control_model=NULL, control_algo=NULL, control_out=NULL,
        thetaBound = 50,
        returnDeps = FALSE,
        batch = FALSE, verbose = FALSE, silent=TRUE,
        initC=TRUE,
        nbrNodes = 1, clusterString=rep("localhost", nbrNodes),
        clusterType=c("PSOCK", "FORK"), cl=NULL, ...)

siena07(alg, batch=FALSE, verbose=FALSE, silent=FALSE,
        useCluster=FALSE, nbrNodes=2,
        thetaValues = NULL,
        returnThetas = FALSE,
        thetaBound = 50,
        targets = NULL,
        initC=TRUE, clusterString=rep("localhost", nbrNodes), tt=NULL,
        parallelTesting=FALSE, clusterIter=!alg$maxlike,
        clusterType=c("PSOCK", "FORK"), cl=NULL, ...)

estimate_onestep(x, fixed=x$fixed, r=1, shortenNames=FALSE)
```

## Arguments

- data:

  Siena data set of class
  [`sienadata`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md).

- effects:

  `sienaEffects` object specifying which effects are included the model.

- control_model:

  Control object for the model, of class
  [`sienaModel`](https://rdrr.io/pkg/RSiena/man/set_algorithm_saom.html).

- control_algo:

  Control object for the algorithm, of class
  [`sienaAlgorithmSettings`](https://stocnet.github.io/rsiena/reference/set_algorithm_saom.md).

- control_out:

  Control object for the output, of class
  [`sienaOutputOptions`](https://stocnet.github.io/rsiena/reference/set_algorithm_saom.md).

- thetaBound:

  Numeric: if at some moment during estimation the maximum absolute
  value of the parameters exceeds `thetaBound`, estimation is
  interrupted. In interactive use, the user is requested to give a
  higher number; if non-numeric input is given, estimation stops. In
  non-interactive use, estimation stops anyway. The check is turned off
  by using `thetaBound=Inf`.

- returnDeps:

  Boolean. Whether to return the simulated networks in Phase 3.

- batch:

  Desired interface: `FALSE` gives a gui (graphical user interface
  implemented as a tcl/tk screen), `TRUE` gives a small (if
  `verbose=FALSE`) amount of printout to the console.

- verbose:

  Produces various output to the console if `TRUE`.

- silent:

  Produces no output to the console if `TRUE`, even if batch mode.

- initC:

  Boolean: set to `TRUE` if the simulation will use C routines
  (currently always needed). Only for use if using multiple processors,
  to ensure all copies are initialised correctly. Ignored otherwise, so
  is set to `TRUE` by default.

- nbrNodes:

  Number of processes to use; when using `siena07`, this is ignored if
  useCluster is `FALSE`.

- clusterString:

  Definitions of clusters. Default set up to use the local machine only.

- clusterType:

  Either "PSOCK" or "FORK". On Windows, must be "PSOCK". On a single
  non-Windows machine may be "FORK", and subprocesses will be formed by
  forking. If "PSOCK", subprocesses are formed using R scripts.

- cl:

  An object of class c("SOCKcluster", "cluster") (see Details).

- alg:

  A control object, of class
  [`sienaAlgorithm`](https://stocnet.github.io/rsiena/reference/set_algorithm_saom.md)`. `

- useCluster:

  Boolean: whether to use a cluster of processes (useful if multiple
  processors are available).

- thetaValues:

  If not `NULL`, this should be a matrix with parameter values to be
  used in Phase 3. The number of columns must be equal to the number of
  estimated parameters in the effects object (if conditional estimation
  is used, without the rate parameters for the conditioning dependent
  variable). Can only be used if `alg$simOnly=TRUE`.

- returnThetas:

  Boolean: whether to return theta values and generated estimation
  statistics of Phase 2 runs.

- targets:

  Numeric vector of length equal to the number of estimated parameters,
  meant to supersede the targets calculated from the data set; see
  "Details". Not for regular use.

- tt:

  A `tcltk` toplevel window. Used if called from the model options
  screen, if `tcltk` is available.

- parallelTesting:

  Boolean. If `TRUE`, sets up random numbers to parallel those in Siena
  3.

- clusterIter:

  Boolean. If `TRUE`, multiple processes execute complete iterations at
  each call. If `FALSE`, multiple processes execute a single wave at
  each call.

- ...:

  Arguments for the simulation function, see
  [`simstats0c`](https://stocnet.github.io/rsiena/reference/simstats0c.md):  
  `prevAns` if a previous reasonable provisional estimate was obtained
  for a similar model;  
  the following are ignored by `siena` (because included here or in
  `control_out`) but can be mentioned when using `siena07`:  
  in any case, `data` and `effects`, as in the examples below;  
  possibly also `returnDeps` if the simulated dependent variables
  (networks, behaviour) should be returned;  
  possibly also `returnChains` or `returnChangeContributions` if the
  simulated sequences (chains) of ministeps or the simulated change
  statistics (contributions) should be returned; this may produce a very
  big file.

- x:

  Object of class `sienaFit`.

- fixed:

  One number or a vector of numbers between 0 and `p`, where `p = x$pp`,
  the number of parameters in `x` excluding the basic rate parameters
  used for conditional estimation; these indicate the fixed parameters.
  Can also be a logical vector, of length `p` indicating these by their
  numbers as given in the print of `x`. If 0, nothing will be fixed.

- r:

  Real number, preferably in `(0,1]`.

- shortenNames:

  Logical. Should the effect names be shortened?

## Details

This is the main function and workhorse of `RSiena`.

For use of `siena07`, it is necessary to specify parameters `data`
(RSiena data set) and `effects` (effects object), which are required
parameters in function
[`simstats0c`](https://stocnet.github.io/rsiena/reference/simstats0c.md).
(These parameters are inserted through '...'.) See the examples.

`siena` runs a Robbins-Monro algorithm for parameter estimation using
the three-phase implementation described in Snijders (2001, 2017), with
(if `findiff=FALSE` in `control_algo`) derivative estimation as in
Schweinberger and Snijders (2007). The default is estimation according
to the Method of Moments as in Snijders, Steglich and Schweinberger
(2007).  
If `gmm=TRUE` in `control_algo` and `myeff` contains one or more `gmm`
statistics as included by function
[`includeGMoMStatistics`](https://stocnet.github.io/rsiena/reference/includeGMoMStatistics.md),
the algorithm employs the Generalized Method of Moments as defined in
Amati, Schoenenberger, and Snijders (2015, 2019).  
For continuous behavior variables defined with `type="continuous"` in  
[`as_dependent_rsiena`](https://stocnet.github.io/rsiena/reference/as_dependent_rsiena.md),
estimation is done as described in Niezink and Snijders (2017).  
If `maxlike=TRUE` in `control_algo`, estimation is done by Maximum
Likelihood implemented as in Snijders, Koskinen and Schweinberger
(2010).  
Phase 1 does a few iterations to estimate the derivative matrix of the
targets with respect to the parameter vector. Phase 2 does the
estimation. Phase 3 runs a simulation to estimate standard errors and
check convergence of the model. The simulation function is called once
for each iteration in these phases and also once to initialise the model
fitting and once to complete it. Unless in batch mode, a tcl/tk screen
is displayed to allow interruption and to show progress.

If `targets` is specified in `control_algo` or in the call of `siena07`
(which should be done only in special cases), and provided that
estimation is by the Method of Moments, the data is not a multi-group
data set and has exactly 2 waves, and if the length of the vector
`targets` is equal to the number of estimated parameters (not counting
the rate parameters estimated by conditional estimation), then the
vector `targets` supersedes the targets calculated from the data set.

It is necessary to check that convergence has been achieved. The rule of
thumb is that the all t-ratios for convergence should be in absolute
value less than 0.1 and the overall maximum convergence ratio should be
less than 0.25. If this was not achieved, the result can be used to
start another estimation run from the estimate obtained, using the
parameter `prevAns` as illustrated in the example below. (This parameter
is inserted through '...' into the function
[`initializeFRAN`](https://stocnet.github.io/rsiena/reference/simstats0c.md).)

For good estimation of standard errors, it is necessary that `n3` in
`control_algo` is large enough. More about this is in the manual. The
default value `n3` is adequate for most explorative use, but for
presentation in publications larger values are necessary, depending on
the data set and model; e.g., `n3=3000` or larger.

Parameters can be tested against zero by dividing the estimate by its
standard error and using an approximate standard normal null
distribution. Further, function
[`test_parameter`](https://stocnet.github.io/rsiena/reference/test_parameter.md)
is available for multi-parameter testing.  
Parameters specified in
[`set_effect`](https://stocnet.github.io/rsiena/reference/set_effect.md)
with `fix=TRUE, test=TRUE` will not be estimated; score tests of their
hypothesized values can be obtained using
[`test_parameter`](https://stocnet.github.io/rsiena/reference/test_parameter.md)
with `method="score"`.

If `simOnly=TRUE` in `control_algo`, which is meant to go together with
`nsub=0`, the calculation of the standard errors and covariance matrix
at the end of Pase 3 is skipped. No estimation is performed. If
`thetaValues` in `control_algo` is not `NULL`, the parameter values in
the rows of this matrix will be used in the consecutive runs of Phase 3.
If `n3` is larger than the number of rows times `nbrNodes` (see below),
the last row of `thetaValues` will continue to be used. The parameter
values actually used will be stored in the output matrix `thetaUsed`.

Multiple processors are used for estimation by MoM to distribute each
iteration in each subphase over the cluster of nodes. The number of
iterations accordingly will be divided (approximately) by the number of
nodes; for phase 2, unless `n2start` is specified in `control_algo`.
This implies that if multiple processors are used, think of dividing
`n2start` by `nbrNodes`.  
For estimation by ML, multiple processing is done per period. Therefore,
for one period (two waves) and one group, this will have no effect.

In the case of using multiple processors, there are two options for
telling `siena` or `siena07` to use them. By specifying the options
`useCluster`, `nbrNodes`, `clusterString` and `initC`, the estimation
will create a `cluster object` that will be used by the `parallel`
package. After finishing the estimation procedure, the estimation will
automatically stop the cluster. Alternatively, instead of having the
function to create a cluster, the user may provide its own by specifying
the option `cl`, similar to what the boot function does in the
[boot](https://CRAN.R-project.org/package=boot) package. By using the
option `cl` the user may be able to create more complex clusters (see
examples below).

If `thetaValues` is not `NULL` and `nbrNodes >= 2`, parameters in Phase
3 will be constant for each set of `nbrNodes` consecutive simulations.
This must be noted in the interpretation, and will be visible in
`thetaUsed` (see below).

The keyword `thetaBound` is used because in practice, parameter values
of Stochastic Actor-oriented Models will be limited in magnitude, and
for usual models values larger than 50 never occur, which means that
when they occur this may be regarded as a signal of divergence of the
algorithm.  
Note that covariates should have large enough standard deviations for
parameters to have moderate values; see the manual.

Function `estimate_onestep` gives the one-step estimate from the
estimates in `x`, where the parameters indicated in `fixed` are fixed at
their values given in `x$requestedEffects`. The step from the current
estimate to the one-step estimate is multiplied by `r`.

## Value

`siena` returns an object of class
[`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md),
some parts of which are:

- f:

  Various characteristics of the data and model definition.

- requestedEffects:

  The included effects in the effects object.

- effects:

  The included effects in the effects object to which are added the main
  effects of the requested interaction effects, if any.

- x:

  The union of the algorithm objects used, of class `sienaAlgorithm`.

- initial_theta:

  Initial parameter value for estimation.

- thetaUsed:

  If `thetaValues` is not `NULL`, the matrix of parameter values
  actually used in the simulations of Phase 3.

- Phase3nits:

  Number of iterations actually performed in phase 3.

- OK:

  Boolean indicating successful termination

- termination :

  Character string, values: "OK", "Error", or "UserInterrupt".
  "UserInterrupt" indicates that the user asked for early termination
  before phase 3.

- theta:

  Estimated value of theta, if `simOnly=FALSE` in `control_algo`. Is of
  class `coef_siena`.

- thetas:

  Matrix, returned if `returnThetas` and `x$nsub >= 1`. First column is
  subphase; further columns are values of theta as generated during this
  subphase of Phase 2.

- sfs:

  Matrix, returned if `returnThetas` and `x$nsub >= 1`. First column is
  subphase; further columns are deviations from targets generated during
  this subphase of Phase 2.

- covtheta:

  Estimated covariance matrix of theta; this is not available if
  `x$simOnly=TRUE`.

- se:

  Vector of standard errors of estimated theta, if `x$simOnly=FALSE`.

- dfra:

  Jacobian matrix of estimated derivatives of expected values of
  estimation statistics w.r.t. parameters.

- sf:

  Matrix of simulated deviations from targets in phase 3.

- sf2:

  Array of periodwise deviations from simulations in phase 3. Not
  included if `x$lessMem=TRUE`.

- W:

  If `x$gmm=TRUE`: Estimated optimal matrix of weights for estimation by
  the Generalized Method of Moments.

- B:

  If `x$gmm=TRUE`: Row-normalized matrix of weights for equating the
  linear combination of estimation statistics to 0, for estimation by
  the Generalized Method of Moments.

- tconv:

  t-statistics for convergence.

- tmax:

  maximum absolute t-statistic for convergence for non-fixed parameters.

- tconv.max:

  overall maximum convergence ratio.

- ac3:

  If `x$maxlike=TRUE`: autocorrelations of statistics in Phase 3.

- targets:

  Observed statistics; for ML, zero vector.

- targets2:

  Observed statistics by wave, starting with second wave; for ML, zero
  matrix.

- ssc:

  Score function contributions for each wave for each simulation in
  phase 3. Not included if finite difference method is used or if
  `x$lessMem=TRUE`.

- scores:

  Score functions, added over waves, for each simulation in phase 3.
  Only included if `x$lessMem=FALSE`.

- regrCoef:

  If `x$dolby` and not `x$maxlike`: regression coefficients of
  estimation statistics on score functions.

- regrCor:

  If `x$dolby` and not `x$maxlike`: correlations between estimation
  statistics and score functions.

- estMeans:

  Estimated means of estimation statistics.

- estMeans.sem:

  If `x$simOnly`: Standard errors of the estimated means of estimation
  statistics.

- sims:

  If `returnDeps=TRUE`: list of simulated dependent variables (networks,
  behaviour). Networks are given as a list of edgelists, one for each
  period.  
  The structure of sims is a nested list:
  `sims[[run]][[group]][[dependent variable]][[period]]`. If
  `x$maxlike=TRUE` and there is only one group and one period, the
  structure is `[[run]][[dependent variable]]`.

- chain:

  If `returnChains = TRUE`: list, or data frame, of simulated chains of
  ministeps.  
  The chain has the structure
  `chain[[run]][[depvar]][[period]][[ministep]]`.

- changeContributions:

  If `returnChangeContributions = TRUE`: list, or data frame, of
  simulated change contributions.  
  The contributions have the structure
  `returnChangeContributions[[run]][[depvar]][[period]][[ministep]]`.

Writes text output to the file indicated for `siena` in `control_output`
and for `siena07` indicated in `alg`.

`estimate_onestep` returns the one-step estimate in which the parameters
indicated in `fixed` are fixed. This is a vector of class `coef_siena`.

## References

Amati, V., Schoenenberger, F., and Snijders, T.A.B. (2015), Estimation
of stochastic actor-oriented models for the evolution of networks by
generalized method of moments. *Journal de la Societe Francaise de St
atistique* **156**, 140–165.

Amati, V., Schoenenberger, F., and Snijders, T.A.B. (2019),
Contemporaneous statistics for estimation in stochastic actor-oriented
co-evolution models. *Psychometrika* **84**, 1068–1096.

Greenan, C. (2015), *Evolving Social Network Analysis: developments in
statistical methodology for dynamic stochastic actor-oriented models*.
DPhil dissertation, University of Oxford.

Niezink, N.M.D., and Snijders, T.A.B. (2017), Co-evolution of Social
Networks and Continuous Actor Attributes. *The Annals of Applied
Statistics* **11**, 1948–1973.

Schweinberger, M., and Snijders, T.A.B. (2007), Markov models for
digraph panel data: Monte Carlo based derivative estimation.
*Computational Statistics and Data Analysis* **51**, 4465–4483.

Snijders, T.A.B. (2001), The statistical evaluation of social network
dynamics. *Sociological Methodology* **31**, 361–395.

Snijders, T.A.B. (2017), Stochastic Actor-Oriented Models for Network
Dynamics. *Annual Review of Statistics and Its Application* **4**,
343–363.

Snijders, T.A.B., Koskinen, J., and Schweinberger, M. (2010). Maximum
likelihood estimation for social network dynamics. *Annals of Applied
Statistics* **4**, 567–588.

Snijders, T.A.B., Steglich, C.E.G., and Schweinberger, Michael (2007),
Modeling the co-evolution of networks and behavior. Pp. 41–71 in
*Longitudinal models in the behavioral and related sciences*, edited by
van Montfort, K., Oud, H., and Satorra, A.; Lawrence Erlbaum.

Steglich, C.E.G., Snijders, T.A.B., and Pearson, M.A. (2010), Dynamic
networks and behavior: Separating selection from influence.
*Sociological Methodology* **40**, 329–393. Information about the
implementation of the algorithm is in
<https://www.stats.ox.ac.uk/~snijders/siena/Siena_algorithms.pdf>.  
Further see <https://www.stats.ox.ac.uk/~snijders/siena/> .

## Author

Ruth Ripley, Tom Snijders, Viviana Amati, Felix Schoenenberger, Nynke
Niezink

## See also

[`sienadata`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md),
[`set_algorithm_saom`](https://stocnet.github.io/rsiena/reference/set_algorithm_saom.md),
[`sienaEffects`](https://stocnet.github.io/rsiena/reference/make_specification.md),
[`test_parameter`](https://stocnet.github.io/rsiena/reference/test_parameter.md).  
There are print, summary and xtable methods for
[`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
objects:
[`print.sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md),
[`xtable`](https://stocnet.github.io/rsiena/reference/xtable.md),
[`combi_sienaFit`](https://stocnet.github.io/rsiena/reference/combi_sienaFit.md).

## Examples

``` r
myalgo <- set_algorithm_saom(nsub=2, n3=100, seed=1293)
# nsub=2, n3=100 is used here for having a brief computation, not for practice.
mynet1 <- as_dependent_rsiena(array(c(tmp3, tmp4), dim=c(32, 32, 2)))
mydata <- make_data_rsiena(mynet1)
myeff <- make_specification(mydata)
ans <- siena(mydata, effects=myeff, control_algo=myalgo, batch=TRUE)
# or, when using the old siena07,
myalgorithm <- sienaAlgorithmCreate(nsub=2, n3=100, seed=1293)
#> If you use this algorithm object, siena07 will create/use an output file Siena.txt .
ans <- siena07(myalgorithm, data=mydata, effects=myeff, batch=TRUE)
#> 
#> Start phase 0 
#> theta: -0.56  0.00 
#> 
#> Start phase 1 
#> Phase 1 Iteration 1 Progress: 0%
#> Phase 1 Iteration 2 Progress: 0%
#> Phase 1 Iteration 3 Progress: 0%
#> Phase 1 Iteration 4 Progress: 1%
#> Phase 1 Iteration 5 Progress: 1%
#> Phase 1 Iteration 10 Progress: 1%
#> Phase 1 Iteration 15 Progress: 2%
#> Phase 1 Iteration 20 Progress: 3%
#> Phase 1 Iteration 25 Progress: 3%
#> Phase 1 Iteration 30 Progress: 4%
#> Phase 1 Iteration 35 Progress: 5%
#> Phase 1 Iteration 40 Progress: 6%
#> Phase 1 Iteration 45 Progress: 6%
#> Phase 1 Iteration 50 Progress: 7%
#> theta: -0.622  0.311 
#> 
#> Start phase 2.1
#> Phase 2 Subphase 1 Iteration 1 Progress: 21%
#> Phase 2 Subphase 1 Iteration 2 Progress: 21%
#> theta -0.699  0.762 
#> ac 0.143 2.034 
#> Phase 2 Subphase 1 Iteration 3 Progress: 21%
#> Phase 2 Subphase 1 Iteration 4 Progress: 21%
#> theta -0.963  1.700 
#> ac 0.234 1.979 
#> Phase 2 Subphase 1 Iteration 5 Progress: 21%
#> Phase 2 Subphase 1 Iteration 6 Progress: 21%
#> theta -1.14  2.02 
#> ac 0.219 1.979 
#> Phase 2 Subphase 1 Iteration 7 Progress: 22%
#> Phase 2 Subphase 1 Iteration 8 Progress: 22%
#> theta -1.22  1.99 
#> ac 0.223 1.968 
#> Phase 2 Subphase 1 Iteration 9 Progress: 22%
#> Phase 2 Subphase 1 Iteration 10 Progress: 22%
#> theta -1.24  1.97 
#> ac 0.267 0.740 
#> theta -1.15  1.78 
#> ac -0.00224 -0.21418 
#> theta: -1.15  1.78 
#> 
#> Start phase 2.2
#> Phase 2 Subphase 2 Iteration 1 Progress: 51%
#> Phase 2 Subphase 2 Iteration 2 Progress: 51%
#> Phase 2 Subphase 2 Iteration 3 Progress: 52%
#> Phase 2 Subphase 2 Iteration 4 Progress: 52%
#> Phase 2 Subphase 2 Iteration 5 Progress: 52%
#> Phase 2 Subphase 2 Iteration 6 Progress: 52%
#> Phase 2 Subphase 2 Iteration 7 Progress: 52%
#> Phase 2 Subphase 2 Iteration 8 Progress: 52%
#> Phase 2 Subphase 2 Iteration 9 Progress: 52%
#> Phase 2 Subphase 2 Iteration 10 Progress: 53%
#> theta -1.13  1.79 
#> ac -0.13555 -0.00968 
#> theta: -1.13  1.79 
#> 
#> Start phase 3 
ans
#> Estimates, standard errors and convergence t-ratios
#> 
#>                               Estimate   Standard   Convergence 
#>                                            Error      t-ratio   
#> 
#> Rate parameters: 
#>   0       Rate parameter       3.0906  ( 0.5393   )             
#> 
#> Other parameters: 
#>   1. eval outdegree (density) -1.1255  ( 0.1749   )   0.2064    
#>   2. eval reciprocity          1.7948  ( 0.3935   )   0.0892    
#> 
#> Overall maximum convergence ratio:    0.2133 
#> 
#> 
#> Total of 428 iteration steps.
#> 
coef(ans)
#>                       coef 
#> outdegree (density) -1.1255
#> reciprocity          1.7948
# or for non-conditional estimation ---------------------------------
myalgo <- set_algorithm_saom(nsub=2, n3=100, cond=FALSE, seed=1273)
ans <- siena(mydata, effects=myeff, control_algo=myalgo, batch=TRUE)
coef(ans)
#>                       coef 
#> outdegree (density) -1.1597
#> reciprocity          1.8181
coef(ans, dropRates=TRUE)
#>                       coef 
#> outdegree (density) -1.1597
#> reciprocity          1.8181
# or if a previous "on track" result ans was obtained ---------------
if (FALSE) { # \dontrun{
ans1 <- siena(mydata, effects=myeff, control_algo=myalgo, prevAns=ans)
         } # }

# Running in multiple processors ------------------------------------
if (FALSE) { # \dontrun{
# Not tested because dependent on presence of processors
# Find out how many processors there are
library(parallel)
(n.clus <- detectCores() - 1)
n.clus <- min(n.clus, 4)  # keep time for other processes
ans2 <- siena(mydata, effects=myeff, control_algo=myalgo, batch=TRUE,
                nbrNodes=n.clus)

# Suppose 8 processors are going to be used.
# Loading the parallel package and creating a cluster
# with 8 processors (this should be equivalent)

library(parallel)
cl <- makeCluster(n.clus)

ans3 <- siena07(myalgorithm, data=mydata, effects=myeff, batch=TRUE, cl = cl)
# I did not succeed in constructing an alternative with siena for this.
# Notice that now -siena- perhaps won't stop the cluster for you.
# stopCluster(cl)

# You can create even more complex clusters using several computers. In this
# example we are creating a cluster with 3*8 = 24 processors on three
# different machines.
#cl <- makePSOCKcluster(
#    rep(c('localhost', 'machine2.website.com' , 'machine3.website.com'), 8),
#    user='myusername', rshcmd='ssh -p PORTNUMBER')

#ans4 <- siena07(myalgorithm, data=mydata, effects=myeff, batch=TRUE, cl = cl)
#stopCluster(cl)
} # }

# for a continuous behavior variable --------------------------------
# simulate behavior data according to dZ(t) = [-0.1 Z + 1] dt + 1 dW(t)
set.seed(123)
y1 <- rnorm(50, 0,3)
y2 <- exp(-0.1) * y1 + (1-exp(-0.1)) * 1/ -0.1 +
                       rnorm(50, 0, (exp(-0.2)- 1) / -0.2 * 1^2)
friend <- as_dependent_rsiena(array(c(s501, s502), dim = c(50,50,2)))
behavior <- as_dependent_rsiena(matrix(c(y1,y2), 50,2), type = "continuous")
(mydata <- make_data_rsiena(friend, behavior))
#> Dependent variables:  friend, behavior 
#> Number of observations: 2 
#> 
#> Nodeset                  Actors 
#> Number of nodes              50 
#> 
#> Dependent variable friend     
#> Type               oneMode    
#> Observations       2          
#> Nodeset            Actors     
#> Densities          0.046 0.047
#> 
#> Dependent variable behavior      
#> Type               continuous    
#> Observations       2             
#> Nodeset            Actors        
#> Range              -6.242 - 6.507
#> 
(myeff <- make_specification(mydata, onePeriodSde = TRUE))
#> SDE init parameters:  -0.1117176 -0.864023 0.8576913 
#> SDE par stand errors: 0.04669358 0.1223113 0.08791327 
#>   name     effectName                  include fix   test  initialValue parm
#> 1 friend   basic rate parameter friend TRUE    FALSE FALSE    4.69604   0   
#> 2 friend   outdegree (density)         TRUE    FALSE FALSE   -1.48852   0   
#> 3 friend   reciprocity                 TRUE    FALSE FALSE    0.00000   0   
#> 4 sde      scale parameter period 1    TRUE    TRUE  FALSE    1.00000   0   
#> 5 behavior wiener (behavior.behavior)  TRUE    FALSE FALSE    0.85769   0   
#> 6 behavior feedback from behavior      TRUE    FALSE FALSE   -0.11172   0   
#> 7 behavior intercept                   TRUE    FALSE FALSE   -0.86402   0   
algorithmMoM <- set_algorithm_saom(nsub=1, n3=20, seed=321)
(ans <- siena(mydata, effects=myeff, control_algo=myalgo, batch=TRUE))
#> SDE init parameters:  -0.1117176 -0.864023 0.8576913 
#> SDE par stand errors: 0.04669358 0.1223113 0.08791327 
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                       Estimate   Standard   Convergence 
#>                                                    Error      t-ratio   
#> Network Dynamics 
#>   1. rate basic rate parameter friend  5.6388  ( 1.8272   )    0.1167   
#>   2. eval outdegree (density)         -2.2362  ( 0.1599   )    0.0536   
#>   3. eval reciprocity                  2.4522  ( 0.3704   )    0.0535   
#> 
#> Continuous Behavior Dynamics
#>   4. eval wiener (behavior.behavior)   0.8646  ( 0.0593   )   -0.0632   
#>   5. eval feedback from behavior      -0.1118  ( 0.0513   )    0.1696   
#>   6. eval intercept                   -0.8645  ( 0.1382   )    0.0975   
#>   7. rate scale parameter period 1     1.0000  (     NA   )   -0.0632   
#> 
#> Overall maximum convergence ratio:    0.2786 
#> 
#> 
#> Total of 673 iteration steps.
#> 

# Accessing simulated networks for ML -------------------------------
# The following is an example for accessing the simulated networks for ML,
# which makes sense only if there are some missing tie variables;
# observed tie variables are identically simulated
# at the moment of observation,
# missing tie variable are imputed in a model-based way.
mat1 <- matrix(c(0,0,1,1,
                 1,0,0,0,
                 0,0,0,1,
                 0,1,0,0),4,4, byrow=TRUE)
mat2 <- matrix(c(0,1,1,1,
                 1,0,0,0,
                 0,0,0,1,
                 0,0,1,0),4,4, byrow=TRUE)
mat3 <- matrix(c(0,1,0,1,
                 1,0,0,0,
                 0,0,0,0,
                 NA,1,1,0),4,4, byrow=TRUE)
mats <- array(c(mat1,mat2,mat3), dim=c(4,4,3))
net <- as_dependent_rsiena(mats, allowOnly=FALSE)
sdat <- make_data_rsiena(net)
alg <- set_algorithm_saom(maxlike=TRUE, nsub=3, n3=100, seed=12534)
effs <- make_specification(sdat)
(ans <- siena(sdat, effects=effs, control_algo=alg,
                              batch=TRUE, returnDeps=TRUE))
#> Estimated by Maximum Likelihood
#> 
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                        Estimate   Standard   Convergence 
#>                                                     Error      t-ratio   
#>   1. rate constant net rate (period 1)  1.9077  (     NA   )    0.0000   
#>   2. rate constant net rate (period 2)  2.0667  (     NA   )    0.0000   
#>   3. eval outdegree (density)          -0.2182  ( 0.7184   )   -0.2215   
#>   4. eval reciprocity                   0.4439  ( 1.1982   )   -0.1650   
#> 
#> Overall maximum convergence ratio:    0.2267 
#> 
#> 
#> Total of 985 iteration steps.
#> 
# See manual Section 10.1 for information about the following functions
edges.to.adj <- function(x,n){
# create empty adjacency matrix
    adj <- matrix(0, n, n)
# put edge values in desired places
    adj[x[, 1:2]] <- x[, 3]
    adj
}
the.edge <- function(x,n,h,k){
    edges.to.adj(x,n)[h,k]
}
# Now show the results
n <- 4
ego <- rep.int(1:n,n)
alter <- rep(1:n, each=n)
# Get the average simulated adjacency matrices for wave 3 (period 2):
ones <- sapply(1:n^2, function(i)
    {mean(sapply(ans$sims,
           function(x){the.edge(x[[1]][[2]][[1]],n,ego[i],alter[i])}))})
# Note that for maximum likelihood estimation,
# if there is one group and one period,
# the nesting levels for group and period are dropped from ans$sims.
cbind(ego,alter,ones)
#>       ego alter ones
#>  [1,]   1     1 0.00
#>  [2,]   2     1 1.00
#>  [3,]   3     1 0.00
#>  [4,]   4     1 0.42
#>  [5,]   1     2 1.00
#>  [6,]   2     2 0.00
#>  [7,]   3     2 0.00
#>  [8,]   4     2 1.00
#>  [9,]   1     3 0.00
#> [10,]   2     3 0.00
#> [11,]   3     3 0.00
#> [12,]   4     3 1.00
#> [13,]   1     4 1.00
#> [14,]   2     4 0.00
#> [15,]   3     4 0.00
#> [16,]   4     4 0.00
matrix(ones,n,n)
#>      [,1] [,2] [,3] [,4]
#> [1,] 0.00    1    0    1
#> [2,] 1.00    0    0    0
#> [3,] 0.00    0    0    0
#> [4,] 0.42    1    1    0
```
