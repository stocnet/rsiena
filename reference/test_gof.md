# Functions to assess goodness of fit for SAOMs

The function `sienaGOF` assesses goodness of fit for a model
specification as represented by an estimated `sienaFit` object created
by [`siena`](https://stocnet.github.io/rsiena/reference/siena.md). This
is done by simulations of auxiliary statistics, that differ from the
statistics used for estimating the parameters. The auxiliary statistics
must be given explicitly.

The fit is good if the average values of the auxiliary statistics over
many simulation runs are close to the values observed in the data. A
Monte Carlo test based on the Mahalanobis distance is used to calculate
frequentist \\p\\-values.

Plotting functions can be used to diagnose bad fit. There are basic
functions for calculating auxiliary statistics available out of the box,
and the user is invited to create additional ones.

`test_gof` and `sienaGOF` perform the same estimation. The first of
these is preferred, the other is kept for backward compatibility.

## Usage

``` r
# S3 method for class 'sienaFit'
test_gof(object, auxiliaryFunction,
    period=NULL, verbose=FALSE, join=TRUE, twoTailed=FALSE,
    cluster=NULL, robust=FALSE, groupName="Data1",
    varName, tested=FALSE, iterations=NULL, giveNAWarning=TRUE, ...)

sienaGOF(object, auxiliaryFunction,
    period=NULL, verbose=FALSE, join=TRUE, twoTailed=FALSE,
    cluster=NULL, robust=FALSE, groupName="Data1",
    varName, tested=FALSE, iterations=NULL, giveNAWarning=TRUE, ...)
# S3 method for class 'sienaGOF'
plot(x, center=FALSE, scale=FALSE, violin=TRUE, key=NULL,
    perc=.05, period=1, showAll=FALSE, position=4, fontsize=12, ...)
# S3 method for class 'sienaGOF'
descriptives(x, center=FALSE, scale=FALSE, perc=.05, key=NULL,
    period=1, showAll=FALSE, ...)
```

## Arguments

- object:

  An object of class
  [`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md),
  produced by a call to
  [`siena`](https://stocnet.github.io/rsiena/reference/siena.md) with
  `returnDeps = TRUE` and `maxlike=FALSE` (the latter is the default,
  the former is not); or a list of such objects; if a list, then the
  first period of each
  [`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  object will be used.  
  If this is a list of
  [`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  objects, where `object` is mentioned below, it refers to the first
  element of this list.

- auxiliaryFunction:

  Function to be used to calculate the auxiliary statistics; this can be
  a user-defined function, e.g. depending on the `sna` or `igraph`
  packages.

  See `Examples` and
  [`test_gof_auxiliary`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
  for more information on the signature of this function. The basic
  signature is  
  `function(index, data, sims, period, groupName, varName, ...)`, where
  `index` is the index of the simulated network, or `NULL` if the
  observed variable is needed; `data` is the observed data object from
  which the relevant variables are extracted; `sims` is the list of
  simulations returned from
  [`siena`](https://stocnet.github.io/rsiena/reference/siena.md);
  `period` is the index of the period; and ... are further arguments
  (like `levls` in the examples below and in
  [`test_gof_auxiliary`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)).

- period:

  Vector of period(s) to be used (may run from 1 to number of waves -
  1). Has an effect only if `join=FALSE`.  
  May be only a single number if `object` is a list of
  [`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  objects.

- verbose:

  Whether to print intermediate results. This may give some peace of
  mind to the user because calculations can take some time.

- join:

  Boolean: should sienaGOF do tests on all of the periods individually
  (`FALSE`), or sum across periods (`TRUE`)?

- twoTailed:

  Whether to use two tails for calculating \\p\\-values on the Monte
  Carlo test. Recommended for advanced users only, as it is probably
  only applicable in rare cases.

- cluster:

  Optionally, a `parallel` or `snow` cluster to execute the auxiliary
  function calculations on.

- robust:

  Whether to use robust estimation of the covariance matrix.

- groupName:

  Name of group; relevant for multi-group data sets.

- varName:

  Name of dependent variable.

- tested:

  A logical vector of length `object$pp` (number of parameters),
  indicating a subset of tested parameters; or `NULL`, indicating all
  tested parameters (see below); or `FALSE`, indicating nothing is to be
  tested.

- iterations:

  Number of iterations for the goodness of fit calculations. If `NULL`,
  the number of simulated data sets in `object`.

- giveNAWarning:

  If `TRUE`, a warning is given if any simulated values are missing.

- x:

  Result from a call to sienaGOF.

- center:

  Whether to center the statistics by median during plotting.

- scale:

  Whether to scale the statistics by range during plotting. scale=`TRUE`
  makes little sense without also center=`TRUE`.

- violin:

  Use violin plots (vs. box plots only)?

- key:

  Keys in the plot for the levels of the auxiliary statistic (as given
  by parameter `levls` in the examples).

- perc:

  1 minus confidence level for the confidence bands (two sided).

- position:

  Position where the observed value is plotted: 1=under, 2=to the left,
  3=above, 4=to the right of the red dot. Can be a single number from 1
  to 4, or a vector with positions for each statistic (possibly
  recycled).

- fontsize:

  Font size for the observed values plotted.

- ...:

  Other arguments; for `test_gof`, e.g., `levls` as a parameter for the
  auxiliary statistic in
  [`test_gof_auxiliary`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md);  
  for `plot.sienaGOF()`, e.g., the usual plotting parameters `main`,
  `xlab`, `ylab`, `cex`, `cex.main`, `cex.lab`, and `cex.axis`.

- showAll:

  If `FALSE`, drops statistics with variance 0.

## Details

This function is used to assess the goodness of fit of an estimated
stochastic actor-oriented model for an arbitrarily defined
multidimensional auxiliary statistic. It operates basically by comparing
the observed values, at the ends of the periods, with the simulated
values for the ends of the periods. The differences are assessed by
combining the components of the auxiliary statistic using the
Mahalanobis distance.

For sienaFit objects that were made for a multi-group data set, if you
are not sure about the `groupName`s to use, these can be retrieved by
the command `"names(dataObject)"` (where `dataObject` is the data used
to produce the input `object`). Mostly they are `"Data1", "Data2"`, etc.

To save computation time, `iterations` can be set to a lower number than
what is available in `object`; this will yield a less precise result.

The function does not work properly for data sets that include a
[`sienaCompositionChange`](https://stocnet.github.io/rsiena/reference/as_composition_siena.md)
object. If you wish to test the fit for such a data set, you need (for
the purpose of fit assessment only) to replace the data set by a data
set where absent actors are represented by structural zeros, and
estimate the same model for this data set with the corresponding effects
object, and use `sienaGOF` for this
[`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
object.

To achieve comparability between simulated and observed dependent
variables, variables that are missing in the data at the start or end of
a period are replaced by 0 (for tie variables) or NA (for behavior
variables).  
If there are any differences between structural values at the beginning
and at the end of a period, these are dealt with as follows. For tie
variables that have a structural value at the start of the period, this
value is used to replace the observed value at the end of the period
(for the goodness of fit assessment only). For tie variables that have a
structural value at the end of the period but a free value value at the
start of the period, the reference value for the simulated values is
lacking; therefore, the simulated values at the end of the period then
are replaced by the structural value at the end of the period (again,
for the goodness of fit assessment only).

The auxiliary statistics documented in
[`test_gof_auxiliary`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
are calculated for the simulated dependent variables in Phase 3 of the
estimation algorithm, returned in `object` because of having used
`returnDeps = TRUE` in the call to
[`siena`](https://stocnet.github.io/rsiena/reference/siena.md). These
statistics should be chosen to represent features of the network that
are not explicitly fit by the estimation procedure but can be considered
important properties that the model at hand should represent well. Some
examples are:

- Outdegree distribution

- Indegree distribution

- Distribution of the dependent behavior variable (if any).

- Distribution of geodesic distances

- Triad census

- Edgewise homophily counts

- Edgewise shared partner counts

- Statistics depending on the combination of network and behavioral
  variables.

The function is written so that the user can easily define other
functions to capture some other relevant aspects of the network,
behaviors, etc.  
This is further illustrated in the help page
[`test_gof_auxiliary`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md).

We recommend the following heuristic approach to model checking:

1.  Check convergence of the estimation.

2.  Assess goodness of fit (primarily using `join=TRUE`) on auxiliary
    statistics, and if necessary refine the model.

3.  Assess time heterogeneity by
    [`sienaTimeTest`](https://stocnet.github.io/rsiena/reference/test_time.md)
    and if there is evidence for time heterogeneity either modify the
    base effects or include time dummy terms.

No general rules can be given about whether time heterogeneity
([`test_time`](https://stocnet.github.io/rsiena/reference/test_time.md))
or goodness of fit using `test_gof` have precedence. This is an
explorative issue.

The `summary` function will display some useful information to help with
model selection if some effects are set in the effects object to be
fixed and tested. In that case, for all parameters indicated in the
vector `tested`, a rough estimator is computed for the Mahalanobis
distance that would be obtained at each proposed specification. This is
then given in the `summary`. This can help guide model selection. This
estimator is called the modified Mahalanobis distance (MMD). See
Lospinoso and Snijders (2019) or the manual for more information.

The following functions are pre-fabricated for ease of use, and can be
passed in as the  
`auxiliaryFunction` with no extra effort; see
[`test_gof_auxiliary`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
and the examples below.

- [`IndegreeDistribution`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)

- [`OutdegreeDistribution`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)

- [`BehaviorDistribution`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)

- [`TriadCensus`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)

- [`mixedTriadCensus`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)

- [`dyadicCov`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)

## Value

The result is of class `sienaGOF`; this is a list of elements of class
`sienaGofTest`; if `join=TRUE`, the list has length 1; if `join=FALSE`,
each list element corresponds to a period analyzed; the list elements
are themselves lists again, including the following elements:

- \- sienaFitName:

  The name of the input `object`.

- \- auxiliaryStatisticName:

  The name of auxiliaryFunction.

- \- Observations:

  The observed values for the auxiliary statistics.

- \- Simulations:

  The simulated auxiliary statistics.

- \- ObservedTestStat:

  The observed Mahalanobis distance in the data.

- \- SimulatedTestStat:

  The Mahalanobis distance for the simulations.

- \- TwoTailed:

  Whether the \\p\\-value corresponds to a one- or two-tailed Monte
  Carlo test.

- \- p:

  The \\p\\-value for the observed Mahalanobis distance in the
  permutation distribution of the simulated Mahalanobis distances.

- \- Rank:

  Rank of the covariance matrix of the simulated auxiliary statistics.

In addition there are several attributes which give, for model
specifications with fixed-and-tested effects, approximations to the
expected Mahalanobis distance for model specifications where each of
these effects would be added. This is reported in the `summary`
method.  
The `plot` method makes violin plots or box plots, with superimposed
confidence bands, for the simulated distributions of all elements of the
`auxiliaryFunction`, with the observed values indicated by red dots; but
statistics with variance 0 are dropped.  
`sienaGOF` objects can also be plotted by package `autograph`.

`descriptives.sienaGOF` returns a matrix giving numerical information
about what is plotted in the `plot` method: maximum, upper percentile,
mean, median, lower percentile, minimum, and standard deviation of the
simulated distributions of the auxiliary statistics, the observed
values, and the proportions of simulated values greater and
greater-or-equal than the observed values. If `center=TRUE` the median
is subtracted from mean, median, and percentiles; if `scale=TRUE` these
numbers and the standard deviation are divided by (maximum - minimum).  
If `showAll=FALSE`, statistics with variance 0 will be dropped.

## References

Lospinoso, J.A. and Snijders, T.A.B. (2019, Goodness of fit for
stochastic actor-oriented models. *Methodological Innovations*,
**12**:2059799119884282.

Also see <https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Josh Lospinoso, modifications by Ruth Ripley and Tom Snijders

## See also

[`siena`](https://stocnet.github.io/rsiena/reference/siena.md),
[`test_gof_auxiliary`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md),
[`test_time`](https://stocnet.github.io/rsiena/reference/test_time.md)

## Examples

``` r
mynet  <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mybeh  <- as_dependent_rsiena(s50a[,1:2], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
myeff  <- make_specification(mydata)
myeff  <- set_effect(myeff, transTrip)
#>   effectNumber effectName          shortName include fix   test  initialValue
#> 1 21           transitive triplets transTrip TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
myeff  <- set_effect(myeff, cycle3, fix=TRUE, test=TRUE)
#>   effectNumber effectName shortName include fix  test initialValue parm
#> 1 41           3-cycles   cycle3    TRUE    TRUE TRUE          0   0   
myeff  <- set_effect(myeff, transTies, fix=TRUE, test=TRUE)
#>   effectNumber effectName      shortName include fix  test initialValue parm
#> 1 44           transitive ties transTies TRUE    TRUE TRUE          0   0   
myalgo <- set_algorithm_saom(nsub=1, n3=20, seed=1291)
# Shorter phases 2 and 3, just for example.
(ans <- siena(mydata, effects=myeff, control_algo=myalgo,
                    silent=TRUE, batch=TRUE, returnDeps=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                      Estimate   Standard   Convergence 
#>                                                   Error      t-ratio   
#> Network Dynamics 
#>   1. rate basic rate parameter mynet  5.9184  ( 0.5067   )   -0.5143   
#>   2. eval outdegree (density)        -2.5589  ( 0.2541   )   -0.3311   
#>   3. eval reciprocity                 2.2408  ( 0.3025   )   -0.1407   
#>   4. eval transitive triplets         0.5488  ( 0.2485   )   -0.3977   
#>   5. eval 3-cycles                    0.0000  (     NA   )   -0.3210   
#>   6. eval transitive ties             0.0000  (     NA   )   -1.0589   
#> 
#> Behavior Dynamics
#>   7. rate rate mybeh period 1         1.1842  ( 0.8272   )   -0.1395   
#>   8. eval mybeh linear shape          0.3306  ( 0.2673   )    0.3293   
#>   9. eval mybeh quadratic shape      -0.0438  ( 0.2130   )   -0.3995   
#> 
#> Overall maximum convergence ratio:    1.2628 
#> 
#> 
#> Score test for 2 parameters:
#> chi-squared = 5.09, p = 0.0787.
#> 
#> Total of 152 iteration steps.
#> 
gofi <- test_gof(ans, IndegreeDistribution, verbose=TRUE, join=TRUE,
                    varName="mynet")
#> Detected 20 iterations and 1 group.
#> Calculating auxiliary statistics for period  1 .
#>   Period 1
#>   > Completed  20  calculations
#> 
summary(gofi)
#> Siena Goodness of Fit ( IndegreeDistribution ), all periods
#> =====
#> Monte Carlo Mahalanobis distance test p-value:  0 
#> -----
#> One tailed test used  (i.e. estimated probability of greater distance than observation).
#> -----
#> Calculated joint MHD = ( 20.49 ) for current model.
plot(gofi)


# Illustration just for showing a case with two dependent networks;
# running time backwards is not meaningful!
mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s503, s501), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,1:2], type="behavior")
mydata <- make_data_rsiena(mynet1, mynet2, mybeh)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, transTrip)
#>   effectNumber effectName                  shortName include fix   test 
#> 1 21           mynet1: transitive triplets transTrip TRUE    FALSE FALSE
#>   initialValue parm
#> 1          0   0   
myeff <- set_effect(myeff, recip, depvar="mynet2")
#>   effectNumber effectName          shortName include fix   test  initialValue
#> 1 771          mynet2: reciprocity recip     TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
# Shorter phases 2 and 3, just for example.
(ans <- siena(mydata, effects=myeff, control_algo=myalgo,
              silent=TRUE, batch=TRUE, returnDeps=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                        Estimate   Standard   Convergence 
#>                                                     Error      t-ratio   
#> Network Dynamics 
#>    1. rate basic rate parameter mynet1  6.0564  ( 1.4294   )    0.0219   
#>    2. eval mynet1: outdegree (density) -2.4895  ( 0.2599   )   -0.1255   
#>    3. eval mynet1: reciprocity          2.1613  ( 0.7951   )   -0.2512   
#>    4. eval mynet1: transitive triplets  0.5351  ( 0.2337   )   -0.5937   
#>    5. rate basic rate parameter mynet2  8.0688  ( 1.8384   )   -0.2178   
#>    6. eval mynet2: outdegree (density) -2.5197  ( 0.4310   )   -0.0158   
#>    7. eval mynet2: reciprocity          2.9134  ( 0.6843   )   -0.0384   
#> 
#> Behavior Dynamics
#>    8. rate rate mybeh period 1          1.1785  ( 0.8512   )   -0.2125   
#>    9. eval mybeh linear shape           0.3423  ( 0.4219   )   -0.0419   
#>   10. eval mybeh quadratic shape       -0.0428  ( 0.1523   )   -0.5547   
#> 
#> Overall maximum convergence ratio:    1.0838 
#> 
#> 
#> Total of 312 iteration steps.
#> 
gofi <- test_gof(ans, IndegreeDistribution, verbose=TRUE, join=TRUE,
                 varName="mynet1")
#> Detected 20 iterations and 1 group.
#> Calculating auxiliary statistics for period  1 .
#>   Period 1
#>   > Completed  20  calculations
#> 
summary(gofi)
#> Siena Goodness of Fit ( IndegreeDistribution ), all periods
#> =====
#> Monte Carlo Mahalanobis distance test p-value:  0.7 
#> -----
#> One tailed test used  (i.e. estimated probability of greater distance than observation).
#> -----
#> Calculated joint MHD = ( 7.3 ) for current model.
plot(gofi)


if (FALSE) { # \dontrun{
(gofi.nc <- test_gof(ans, IndegreeDistribution, cumulative=FALSE,
                     varName="mynet1"))
# cumulative is an example of "...".
plot(gofi.nc)
descriptives(gofi.nc)

(gofi2 <- test_gof(ans, IndegreeDistribution, varName="mynet2"))
plot(gofi2)

(gofb <- test_gof(ans, BehaviorDistribution, varName = "mybeh"))
plot(gofb)

(gofo <- test_gof(ans, OutdegreeDistribution, varName="mynet1",
                  levls=0:6, cumulative=FALSE))
# levls is another example of "...".
plot(gofo)
} # }

## A demonstration of using multiple processes
if (FALSE) { # \dontrun{
library(parallel)
(n.clus <- detectCores() - 1)
n.clus <- min(n.clus, 4)  # keep time for other processes
myalgorithm.c <- sienaAlgorithmCreate(nsub=4, n3=1000, seed=1265)
(ans.c <- siena(mydata, effects=myeff, control_algo=myalgo,
                nbrNodes=n.clus, silent=TRUE, batch=TRUE,
        returnDeps=TRUE))
(ans.c <- siena07(myalgorithm.c, data=mydata, effects=myeff, batch=TRUE,
                returnDeps=TRUE, useCluster=TRUE, nbrNodes=n.clus))
gofi.1 <- test_gof(ans.c, TriadCensus, verbose=TRUE, varName="mynet1")
cl <- makeCluster(n.clus)
gofi.cl <- test_gof(ans.c, TriadCensus, varName="mynet1", cluster=cl)
cl2 <- makeCluster(2)
gofi.cl2 <- test_gof(ans.c, TriadCensus, varName="mynet1", cluster=cl2)
# compare simulation times
attr(gofi.1,"simTime")
attr(gofi.cl,"simTime")
attr(gofi.cl2,"simTime")
} # }
```
