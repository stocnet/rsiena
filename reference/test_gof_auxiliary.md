# Auxiliary functions for goodness of fit assessment by [`test_gof`](https://stocnet.github.io/rsiena/reference/test_gof.md)

The functions given here are auxiliary to function
[`test_gof`](https://stocnet.github.io/rsiena/reference/test_gof.md)
which assesses goodness of fit for actor-oriented models.

The auxiliary functions are, first, some functions of networks or
behaviour (i.e., statistics) for which the simulated values for the
fitted model are compared to the observed value; second, some extraction
functions to extract the observed and simulated networks and/or
behaviour from the
[`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
object produced by
[`siena`](https://stocnet.github.io/rsiena/reference/siena.md) with
`returnDeps=TRUE`.

These functions are exported here mainly to enable users to write their
own versions. At the end of this help page some non-exported functions
are listed. These are not exported because they depend on packages that
are not in the R base distribution; and to show templates for readers
wishing to contruct their own functions.

## Usage

``` r
OutdegreeDistribution(i, obsData, sims, period, groupName, varName,
         levls=0:8, cumulative=TRUE)

IndegreeDistribution(i, obsData, sims, period, groupName, varName,
         levls=0:8, cumulative=TRUE)

BehaviorDistribution(i, obsData, sims, period, groupName, varName,
         levls=NULL, cumulative=TRUE)

TriadCensus(i, obsData, sims, period, groupName, varName, levls=1:16)

mixedTriadCensus(i, obsData, sims, period, groupName, varName)

dyadicCov(i, obsData, sims, period, groupName, varName, dc)

egoAlterCombi(i, obsData, sims, period, groupName, varName, trafo=NULL)

egoAlterCovarComb(i, obsData, sims, period, groupName, varName, covar)

AC_Moran(i, obsData, sims, period, groupName, varName, depth=3)

AC_Geary(i, obsData, sims, period, groupName, varName, depth=3) 

sparseMatrixExtraction(i, obsData, sims, period, groupName, varName)

networkExtraction(i, obsData, sims, period, groupName, varName)

behaviorExtraction(i, obsData, sims, period, groupName, varName)
```

## Arguments

- i:

  Index number of simulation to be extracted, ranging from 1 to
  `length(sims)`; if NULL, the data observation will be extracted.

- obsData:

  The observed data set to which the model was fitted; normally this is
  `x$f` where `x` is the
  [`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  object for which the fit is being assessed.

- sims:

  The simulated data sets to be compared with the observed data;
  normally this is `x$sims` where `x` is the
  [`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  object for which the fit is being assessed.

- period:

  Period for which data and simulations are used (may run from 1 to
  number of waves - 1).

- groupName:

  Name of group; relevant for multi-group data sets; defaults in
  [`test_gof`](https://stocnet.github.io/rsiena/reference/test_gof.md)
  to "`Data1`".

- varName:

  String, name of dependent variable. For auxiliary statistics that are
  for two dependent variables it should be a vector of two strings.

- levls:

  Levels used as values of the auxiliary statistic. For
  `BehaviorDistribution`, this defaults to the observed range of values.

- cumulative:

  Are the distributions to be considered as raw or cumulative (\<=)
  distributions?

- dc:

  Dyadic covariate: either a matrix with dimensions \\n \times n\\; or,
  as period-dependent values, an array with dimensions \\n \times n
  \times (M-1)\\; where \\n\\ is the number of actors and \\M\\ is the
  number of waves. There may be more time points, but those after
  \\(M-1)\\ will not be used.

- trafo:

  For `egoAlterCombi`: transformation of the dependent behavior
  variable. Default: identity function.

- covar:

  For `egoAlterCovarComb`: arbitrary monadic variable, vector of length
  \\n\\, the number of actors.

- depth:

  Positive integer, specifying the maximum directed path length used for
  the network autocorrelation measures

## Details

The statistics should be chosen to represent features of the network
that are not explicitly fit by the estimation procedure but can be
considered important properties that the model at hand should represent
well. The three given here are far from a complete set; they will be
supplemented in due time by statistics depending on networks and
behavior jointly. The examples below give a number of other statistics,
using the packages `sna` and `igraph`.

The `levls` parameter must be adapted to the range of values that is
considered important. For indegrees and outdegrees, the whole range
should usually be covered. If the range is large, which could be the
case, e.g., for indegrees of two-mode networks where the second mode has
few nodes, think about the possibility of making a selection such as
`levls=5*(0:20)` or `levls=c(0:4,5*(1:20))`; which in most cases will
make sense only if `cumulative=TRUE`.

The method signature for the auxiliary statistics generally is  
`function(i, obsData, sims, period, groupName, varName, ...)`. For
constructing new auxiliary statistics, it is helpful to study the code
of `OutdegreeDistribution`,  
`IndegreeDistribution`, and `BehaviorDistribution` and of the example
functions below.

`TriadCensus` returns the distribution of the Holland-Leinhardt triad
census according to the algorithm by Batagelj and Mrvar (implementation
by Parimalarangan, Slota, and Madduri). An alternative is the
`TriadCensus.sna` function mentioned below, from package `sna`, which
gives the same results. Here the `levls` parameter can be used to
exclude some triads, e.g., for non-directed networks.  
The Batagelj-Mrvar algorithm is optimized for sparse, large graphs and
may be much faster than the procedure implemented in `sna`. For dense
graphs the `sna` procedure may be faster.

`dyadicCov` assumes that `dc` is a categorical dyadic variable, and
returns the frequencies of the non-zero values for realized ties. It is
recommended to do this for a categorical covariate. Since zero values of
dc are not counted, it may be advisable to code dc so that all
non-diagonal values are non-zero, and all diagonal values are zero.

`egoAlterCombi` returns the frequencies of realized ties for each
ego-alter combination of values of the dependent behavior variable,
transformed by trafo; if `NULL`, untransformed.  
The range of this transformation should preferably have 5 or fewer
values, and definitely not 10 or more, as this would lead to problems in
the coding of ego-alter combinations.  
`egoAlterCovarComb` does the same, for arbitrary monadic variables;
e.g., transformed or untransformed covariates.  
Here also, the range of `covar` should preferably have 5 or fewer
values. Missing values are allowed.

## Value

`OutdegreeDistribution` returns a named vector, the distribution of the
observed or simulated outdegrees for the values in `levls`.

`IndegreeDistribution` returns a named vector, the distribution of the
observed or simulated indegrees for the values in `levls`.

`BehaviorDistribution` returns a named vector, the distribution of the
observed or simulated behavioral variable for the values in `levls`.

`TriadCensus` returns a named vector, the distribution of the
Holland-Leinhardt triad census according to the algorithm by Batagelj
and Mrvar.

`mixedTriadCensus` returns a named vector, the distribution of the mixed
triad census of Hollway, Lomi, Pallotti, and Stadtfeld (2017). See their
Figure 1 for the meaning of the codes. In this figure, ties between the
bottom nodes are for the first network, ties from the bottom to the top
nodes are for the second network. The mixed triad census can be used for
pairs of dependent networks of which the first must be one-mode and the
second can be one-mode or two-mode. If the second is one-mode, the set
of triads considered is only a subset of all mixed triads, and ties in
the figure are directed upward; existence of other ties is not
considered.

`dyadicCov` returns a named vector, the frequencies of the non-missing
non-zero values dc(ego,alter) of the observed or simulated (ego,alter)
ties.

`AC_Moran` returns the Moran network autocorrelation coefficients for
directed distances `1, 2, ..., depth`, rounded to 3 decimals.

`AC_Geary` returns the Geary network autocorrelation coefficients for
directed distances `1, 2, ..., depth`, rounded to 3 decimals.

`egoAlterCombi` and `egoAlterCovarComb` return a named vector with the
frequencies of realized ties for ego-alter combinations as indicated
above. The range of `trafo` or `covar`, respectively, should be a subset
of the values `0, 1, 2, ..., 9`. Then the name is composed of a number
having two digits; the first digit is ego's value, the second alter's
value.

`sparseMatrixExtraction` returns the simulated network as a sparse
matrix in the `"TsparseMatrix-class"`; this is the virtual class for
sparse numeric matrices represented by triplets in the `Matrix`
package.  
Tie variables for ordered pairs with a missing value for wave=period or
period+1 are zeroed; note that this also is done in `RSiena` for
calculation of target statistics. Tie variables that are structurally
determined at the beginning of a period are used to replace observed
values at the end of the period; tie variables that are structurally
determined at the end, but not the beginning, of a period are used to
replace simulated values at the end of the period.  
To treat the objects returned by this function as regular matrices, it
is necessary to attach the `Matrix` package in your session.

`networkExtraction` returns the network as an edge list of class
`network` according to the `network` package (used for package `sna`).
Missing values and structural values are treated as in
`sparseMatrixExtraction`, see above.

`behaviorExtraction` returns the dependent behavior variable as an
integer vector. Values for actors with a missing value for wave=period
or period+1 are transformed to `NA`.

## References

Batagelj, V., and Mrvar, A. (2001), A subquadratic triad census
algorithm for large sparse networks with small maximum degree. *Social
Networks*, **23**, 237–243.

Holland, P.W., and Leinhardt, S. (1976), Local structure in social
networks. *Sociological Methodology*, **6**, 1–45.

Hollway, J., Lomi, A., Pallotti, F., and Stadtfeld, C. (2017),
Multilevel social spaces: The network dynamics of organizational fields.
*Network Science*, **5**, 187–212.

Lospinoso, J.A. and Snijders, T.A.B. (2019), Goodness of fit for
stochastic actor-oriented models. *Methodological Innovations*,
**12**:2059799119884282.

Parimalarangan S., Slota, G.M., and Madduri, K. (2017), Fast parallel
graph triad census and triangle counting on shared-memory platforms,
*2017 IEEE International Parallel and Distributed Processing Symposium
Workshops (IPDPSW)*, Lake Buena Vista, FL, pp. 1500-1509.

## Author

Josh Lospinoso, Tom Snijders

## See also

[`siena`](https://stocnet.github.io/rsiena/reference/siena.md),
[`test_gof`](https://stocnet.github.io/rsiena/reference/test_gof.md)

## Examples

``` r
### For use out of the box:

mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,1:2], type="behavior")
mydycov <- matrix(rep(1:5, 500), 50, 50) # artificial, just for trying
mydata <- make_data_rsiena(mynet1, mybeh)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, list(transTies, cycle3))
#>   effectNumber effectName      shortName include fix   test  initialValue parm
#> 1 41           3-cycles        cycle3    TRUE    FALSE FALSE          0   0   
#> 2 44           transitive ties transTies TRUE    FALSE FALSE          0   0   
# Shorter phases 2 and 3, just for example:
myalgo <- set_algorithm_saom(nsub=1, n3=50, seed=122)
(ans <- siena(mydata, effects=myeff, control_algo=myalgo,
                                returnDeps=TRUE, silent=TRUE, batch=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                       Estimate   Standard   Convergence 
#>                                                    Error      t-ratio   
#> Network Dynamics 
#>   1. rate basic rate parameter mynet1  6.6463  ( 3.6467   )   -0.0572   
#>   2. eval outdegree (density)         -2.6155  ( 0.2693   )   -0.4537   
#>   3. eval reciprocity                  1.9720  ( 0.2606   )   -0.4184   
#>   4. eval 3-cycles                     0.2869  ( 0.3186   )   -0.5529   
#>   5. eval transitive ties              0.8550  ( 0.2896   )   -0.3299   
#> 
#> Behavior Dynamics
#>   6. rate rate mybeh period 1          1.2018  ( 0.3102   )    0.0240   
#>   7. eval mybeh linear shape           0.3186  ( 0.1805   )   -0.2794   
#>   8. eval mybeh quadratic shape       -0.0498  ( 0.5535   )   -0.2177   
#> 
#> Overall maximum convergence ratio:    0.8551 
#> 
#> 
#> Total of 337 iteration steps.
#> 
# NULL for the observations:
OutdegreeDistribution(NULL, ans$f, ans$sims, period=1, groupName="Data1",
  levls=0:7, varName="mynet1")
#>  0  1  2  3  4  5  6  7 
#>  3 15 27 42 47 50 50 50 
dyadicCov(NULL, ans$f, ans$sims, period=1, groupName="Data1",
  dc=mydycov, varName="mynet1")
#>  1  2  3  4  5 
#> 31 25 14 23 23 
# An arbitrary selection for simulation run i:
IndegreeDistribution(5, ans$f, ans$sims, period=1, groupName="Data1",
  varName="mynet1")
#>  0  1  2  3  4  5  6  7  8 
#> 10 19 31 39 47 49 49 50 50 
BehaviorDistribution(20, ans$f, ans$sims, period=1, groupName="Data1",
  varName="mybeh")
#>  1  2  3  4  5 
#>  2 14 30 41 50 
sparseMatrixExtraction(50, ans$f, ans$sims, period=1, groupName="Data1",
  varName="mynet1")
#> 50 x 50 sparse Matrix of class "dgTMatrix"
#>                                                                                
#>  [1,] . . . . . . . . . . . . . 1 . . . . . . . . . . . . . . . . . . . . . . .
#>  [2,] . . . . . . 1 . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#>  [3,] . . . 1 . . . . 1 . . . . . . . 1 . . . . . . . . . . . . . . . . . . . .
#>  [4,] . . 1 . . . . . 1 . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#>  [5,] . . . . . . . . . . . . . . . 1 . . . . . . . . . . . . . . . . . . . . .
#>  [6,] . . . . . . . . . . . . . . . . . . . . . . . . . . . . . 1 . . . . . . .
#>  [7,] . . . . . . . . . . . 1 . . . . . . . . . . . . . . . . . . . . . . . . .
#>  [8,] . . . . . . . . . . . . . . . . . . 1 . . . . . . . . . . . . . . . . . .
#>  [9,] . . 1 1 . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#> [10,] . . . . . . . . . . 1 . . . 1 . . . . . . . . . . . . . . . . 1 . . . . .
#> [11,] . . . . . . . . . 1 . . . . 1 1 . . . . . . . . . . . . . . . . . . . . .
#> [12,] . . . . . . 1 . . . 1 . . . . . . . . . . . . . . . . . . . . . . . 1 . .
#> [13,] . . . . . . . . . . 1 . . . . . . . . . . . . . . . . . . . . . . . . . .
#> [14,] . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#> [15,] . . . . . . . . . 1 . . . . . 1 . . . . . . . . . . . . . . . . . . . . .
#> [16,] . . . . . . . . . . 1 . . . 1 . . . . . . . . . . . . . . . . . . . . . .
#> [17,] . . . . . . . . . . . . . . . . . . 1 . . 1 . 1 . . . . . . . . . . . . .
#> [18,] . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#> [19,] . . . . . . . . . . . . . . . . 1 . . . . . . 1 . . . . . . . . . . . . .
#> [20,] . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#> [21,] . . . . . . . . . . . . . . . . . . . . . 1 . . . . . . . . . . . . . . .
#> [22,] . . . . . . . . . . . . . . . . 1 . 1 . 1 . . . . . . . . . 1 . . . . . .
#> [23,] . . . . . . . . . . . . . . . 1 . 1 . . . . . . . . . . . . . . . . . . .
#> [24,] . . . . . . . . . . . . . . . . 1 . . . . . . . . . . . . . . . . . . . .
#> [25,] . . . . . 1 . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#> [26,] . . . . . . . . . . . . . . . . . . . . . . . . . . . . . 1 . . . . . . .
#> [27,] . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#> [28,] . . . . . . . . . . . . . . . . . . 1 . . . . . . . . . . . . . . . . . .
#> [29,] . . . . . . . . . . . . . . . . . . . . . . . . . 1 . . . 1 . . . . . . .
#> [30,] . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . 1 . . . .
#> [31,] . . . . . . . . . . . . . . . . . . . . . 1 . . . . . . . . . 1 . . . . 1
#> [32,] . . . . . . . . . 1 . . . . . . . . . . . . . . . . . . . . 1 . . . . . .
#> [33,] . . . . . 1 . . . . . . . . . . . . . . . . . . . . . . . 1 . . . . . . .
#> [34,] . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . 1 . . . . . 1
#> [35,] . . . . . 1 . . . . . . . . . . . 1 . . . . . . . . . . . . . . . . . . .
#> [36,] . . . . . . . . 1 . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#> [37,] . . . . . . . . . . . . . 1 . . . . . . . . . . . . . . . . 1 1 . . . . .
#> [38,] . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . 1 .
#> [39,] . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#> [40,] . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#> [41,] . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . 1 .
#> [42,] . . . . . . 1 . . . . 1 . . . . . . . . . . . . . . . . . . . . . . . . .
#> [43,] . . . . . . . . . . . . . . . . . . . . . 1 . . . . . . . . . . . . 1 . .
#> [44,] . . . . . . 1 . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#> [45,] . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#> [46,] . . . . . . 1 . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#> [47,] . . . . . . . . 1 . . . . . . . . . . . . . . . 1 . . . . . 1 1 . . . . .
#> [48,] . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#> [49,] . . . . . . . . . . . . . . . . 1 . . . 1 . . 1 . . . . . . . 1 . . . . .
#> [50,] . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
#>                                
#>  [1,] . . . . . . . . . . . . .
#>  [2,] . . . . . . . . . . . . .
#>  [3,] . . . . . . . . . . . . .
#>  [4,] . . 1 . . . . . . . . . .
#>  [5,] . . . . . . . . . . . . .
#>  [6,] . . . . . . . . . . . . .
#>  [7,] . . . . 1 1 1 . . . . . .
#>  [8,] . . . . . 1 . . . . . . .
#>  [9,] . . . . . . . . . . . . .
#> [10,] . . . . . . . . . . . . .
#> [11,] . . . . . . . . . . . . .
#> [12,] . . . . 1 . . . . . . . .
#> [13,] . . . . . . . . . . . . .
#> [14,] . . . . . . . . . . . . .
#> [15,] . . . . . . . . . . . . .
#> [16,] . . . . . . . . . . . . .
#> [17,] . . . . . . . . . . . . .
#> [18,] . . . . . . . . . . . . .
#> [19,] . . . . . . . . . . . . .
#> [20,] . . . . . . . . . . . . .
#> [21,] . . . . . . . . . . . . .
#> [22,] . . . . . 1 . . . . . . .
#> [23,] . . . . . . . . . . . . .
#> [24,] . . . . . . . . . . . . .
#> [25,] . . . . . . . . . . . . .
#> [26,] . . . . . . . . . . . . .
#> [27,] . . . . . . . . . . . . .
#> [28,] . . . . . . . . . . . . .
#> [29,] . . . . . . . . . . . . .
#> [30,] . . . . . . . . . . . . .
#> [31,] . . . . . . . . . . . . .
#> [32,] . . 1 . . . . . . 1 . . .
#> [33,] . . . . . . . . . . . . .
#> [34,] . . . . . . . . . . . . .
#> [35,] . . . . . . . . . . . . .
#> [36,] 1 . . 1 . . . . . . . . .
#> [37,] . . . . . . . . . . . . .
#> [38,] . . . 1 . . . . . . . . .
#> [39,] . . . . . . . . . . . . .
#> [40,] . . . . . . . . . . . . .
#> [41,] 1 . . . . . . . . . . . .
#> [42,] . . . . . . 1 . . . . . .
#> [43,] . . . . . . . . . . . . .
#> [44,] . . . . 1 . . . . . . . .
#> [45,] . . . . . . . . . . . . .
#> [46,] . . . . . . 1 . . . . . .
#> [47,] . . . . . . . . . . 1 . .
#> [48,] . . . 1 . . . . . . . . .
#> [49,] . . . . . . . . . . . . .
#> [50,] . . . . . . . . . . . . .
networkExtraction(40, ans$f, ans$sims, period=1, groupName="Data1",
  varName="mynet1")
#>  Network attributes:
#>   vertices = 50 
#>   directed = TRUE 
#>   hyper = FALSE 
#>   loops = FALSE 
#>   multiple = FALSE 
#>   total edges= 100 
#>     missing edges= 0 
#>     non-missing edges= 100 
#> 
#>  Vertex attribute names: 
#>     vertex.names 
#> 
#> No edge attributes
behaviorExtraction(50, ans$f, ans$sims, period=1, groupName="Data1",
  varName="mybeh")
#>  [1] 3 2 3 3 4 3 4 4 2 4 5 5 1 4 3 4 2 4 4 2 2 3 5 3 4 4 2 3 3 1 5 4 3 2 2 4 1 3
#> [39] 2 2 4 5 1 5 2 2 3 2 1 1

gofi <- test_gof(ans, IndegreeDistribution, verbose=TRUE, join=TRUE,
  varName="mynet1")
#> Detected 50 iterations and 1 group.
#> Calculating auxiliary statistics for period  1 .
#>   Period 1
#>   > Completed  50  calculations
#> 
gofi
#> Siena Goodness of Fit ( IndegreeDistribution ), all periods
#> =====
#> Monte Carlo Mahalanobis distance test p-value:  0.74 
#> -----
#> One tailed test used  (i.e. estimated probability of greater distance than observation).
#> -----
#> Calculated joint MHD = ( 4.73 ) for current model.
plot(gofi)


(gofo <- test_gof(ans, OutdegreeDistribution, verbose=TRUE, join=TRUE,
    varName="mynet1", cumulative=FALSE))
#> Detected 50 iterations and 1 group.
#> Calculating auxiliary statistics for period  1 .
#>   Period 1
#>   > Completed  50  calculations
#> 
#> Siena Goodness of Fit ( OutdegreeDistribution ), all periods
#> =====
#> Monte Carlo Mahalanobis distance test p-value:  0.46 
#> **Note: Only 8 statistics are necessary in the auxiliary function.
#> -----
#> One tailed test used  (i.e. estimated probability of greater distance than observation).
#> -----
#> Calculated joint MHD = ( 7.55 ) for current model.
# cumulative is an example of "\dots".
plot(gofo)


(gofb <- test_gof(ans, BehaviorDistribution, varName = "mybeh",
    verbose=TRUE, join=TRUE, cumulative=FALSE))
#> Detected 50 iterations and 1 group.
#> Calculating auxiliary statistics for period  1 .
#>   Period 1
#>   > Completed  50  calculations
#> 
#> Siena Goodness of Fit ( BehaviorDistribution ), all periods
#> =====
#> Monte Carlo Mahalanobis distance test p-value:  0.52 
#> **Note: Only 4 statistics are necessary in the auxiliary function.
#> -----
#> One tailed test used  (i.e. estimated probability of greater distance than observation).
#> -----
#> Calculated joint MHD = ( 3.15 ) for current model.
plot(gofb)


(gof_moran <- test_gof(ans, AC_Moran, verbose=TRUE, join=TRUE,
    varName=c("mynet1","mybeh")))
#> Detected 50 iterations and 1 group.
#> Calculating auxiliary statistics for period  1 .
#>   Period 1
#>   > Completed  50  calculations
#> 
#> Siena Goodness of Fit ( AC_Moran ), all periods
#> =====
#> Monte Carlo Mahalanobis distance test p-value:  0 
#> -----
#> One tailed test used  (i.e. estimated probability of greater distance than observation).
#> -----
#> Calculated joint MHD = ( 44.35 ) for current model.
plot(gof_moran)


(gof_geary <- test_gof(ans, AC_Geary, verbose=TRUE, join=TRUE,
    varName=c("mynet1","mybeh")))
#> Detected 50 iterations and 1 group.
#> Calculating auxiliary statistics for period  1 .
#>   Period 1
#>   > Completed  50  calculations
#> 
#> Siena Goodness of Fit ( AC_Geary ), all periods
#> =====
#> Monte Carlo Mahalanobis distance test p-value:  0.06 
#> -----
#> One tailed test used  (i.e. estimated probability of greater distance than observation).
#> -----
#> Calculated joint MHD = ( 6.85 ) for current model.
plot(gof_geary)



traf <- function(z){pmax(pmin(z,4),2)}
(gofea <- test_gof(ans, egoAlterCombi, verbose=TRUE, join=TRUE,
    varName=c("mynet1","mybeh"), trafo=traf))
#> Detected 50 iterations and 1 group.
#> Calculating auxiliary statistics for period  1 .
#>   Period 1
#>   > Completed  50  calculations
#> 
#> Siena Goodness of Fit ( egoAlterCombi ), all periods
#> =====
#> Monte Carlo Mahalanobis distance test p-value:  0.02 
#> -----
#> One tailed test used  (i.e. estimated probability of greater distance than observation).
#> -----
#> Calculated joint MHD = ( 18.71 ) for current model.
plot(gofea)

descriptives(gofea, showAll=TRUE)
#>                   22        23        24      32        33      34        42
#> max        31.000000 18.000000 21.000000 20.0000 30.000000 21.0000 25.000000
#> perc.upper 26.000000 18.000000 19.000000 20.0000 20.000000 19.0000 23.000000
#> mean       14.360000 10.440000 12.000000 10.0400  7.360000 12.0400 12.040000
#> median     14.000000 10.000000 12.000000  9.0000  6.000000 11.0000 11.000000
#> perc.lower  3.000000  4.000000  4.000000  4.0000  1.000000  6.0000  5.000000
#> min         3.000000  4.000000  4.000000  4.0000  1.000000  6.0000  5.000000
#> sd          6.258904  3.648651  3.907084  3.3133  5.169613  3.3133  3.901648
#> obs        26.000000  5.000000 11.000000  6.0000  9.000000  8.0000 10.000000
#> p>          0.020000  0.900000  0.560000  0.9000  0.220000  0.8800  0.660000
#> p>=         0.040000  0.960000  0.620000  0.9400  0.320000  0.9400  0.700000
#>                   43        44
#> max        21.000000 38.000000
#> perc.upper 17.000000 35.000000
#> mean       12.360000 20.920000
#> median     13.000000 21.000000
#> perc.lower  3.000000  5.000000
#> min         3.000000  5.000000
#> sd          3.173616  7.015551
#> obs        12.000000 29.000000
#> p>          0.560000  0.100000
#> p>=         0.640000  0.160000

cova <- c(rep(1:3, 16), NA, 1)
(gofea <- test_gof(ans, egoAlterCovarComb, verbose=TRUE, join=TRUE,
    varName="mynet1", covar=cova))
#> Detected 50 iterations and 1 group.
#> Calculating auxiliary statistics for period  1 .
#>   Period 1
#>   > Completed  50  calculations
#> 
#> Siena Goodness of Fit ( egoAlterCovarComb ), all periods
#> =====
#> Monte Carlo Mahalanobis distance test p-value:  0.24 
#> -----
#> One tailed test used  (i.e. estimated probability of greater distance than observation).
#> -----
#> Calculated joint MHD = ( 11.02 ) for current model.
plot(gofea)


(gofdc <- test_gof(ans, dyadicCov, verbose=TRUE, join=TRUE,
    dc=mydycov, varName="mynet1"))
#> Detected 50 iterations and 1 group.
#> Calculating auxiliary statistics for period  1 .
#>   Period 1
#>   > Completed  50  calculations
#> 
#> Siena Goodness of Fit ( dyadicCov ), all periods
#> =====
#> Monte Carlo Mahalanobis distance test p-value:  0.84 
#> -----
#> One tailed test used  (i.e. estimated probability of greater distance than observation).
#> -----
#> Calculated joint MHD = ( 2.28 ) for current model.
plot(gofdc)


(goftc <- test_gof(ans, TriadCensus, verbose=TRUE, join=TRUE,
    varName="mynet1"))
#> Detected 50 iterations and 1 group.
#> Calculating auxiliary statistics for period  1 .
#>   Period 1
#>   > Completed  50  calculations
#> 
#> Siena Goodness of Fit ( TriadCensus ), all periods
#> =====
#> Monte Carlo Mahalanobis distance test p-value:  0 
#> **Note: Only 15 statistics are necessary in the auxiliary function.
#> -----
#> One tailed test used  (i.e. estimated probability of greater distance than observation).
#> -----
#> Calculated joint MHD = ( 50.33 ) for current model.
plot(goftc, center=TRUE, scale=TRUE)

# For this type of auxiliary statistics
# it is advisable in the plot to center and scale.
# note the keys at the x-axis (widen the plot if they are not clear).
descriptives(goftc)
#>                   003       012       102      021D      021U     021C
#> max        16782.0000 2472.0000 1889.0000 28.000000 35.000000 65.00000
#> perc.upper 16726.0000 2297.0000 1735.0000 23.000000 31.000000 56.00000
#> mean       16068.2000 1917.1000 1401.3600 13.840000 18.960000 37.00000
#> median     16045.0000 1935.0000 1382.0000 13.000000 19.000000 36.00000
#> perc.lower 15573.0000 1391.0000 1048.0000  5.000000 10.000000 19.00000
#> min        15573.0000 1391.0000 1048.0000  5.000000 10.000000 19.00000
#> sd           268.4862  212.6341  189.5351  4.523679  6.054042 10.17199
#> obs        15927.0000 1956.0000 1530.0000 24.000000 19.000000 30.00000
#> p>             0.6600    0.3800    0.2400  0.020000  0.420000  0.74000
#> p>=            0.6600    0.4000    0.2400  0.020000  0.520000  0.76000
#>                 111D     111U      030T      030C       201     120D     120U
#> max        75.000000 73.00000 4.0000000 4.0000000 40.000000 5.000000 4.000000
#> perc.upper 74.000000 73.00000 3.0000000 2.0000000 38.000000 5.000000 4.000000
#> mean       50.720000 48.08000 1.2000000 0.2800000 22.840000 2.140000 1.580000
#> median     51.000000 49.00000 1.0000000 0.0000000 22.000000 2.000000 1.000000
#> perc.lower 30.000000 24.00000 0.0000000 0.0000000  6.000000 0.000000 0.000000
#> min        30.000000 24.00000 0.0000000 0.0000000  6.000000 0.000000 0.000000
#> sd          9.587492 10.83615 0.9897433 0.7010197  8.657567 1.293784 1.011969
#> obs        46.000000 26.00000 2.0000000 0.0000000 14.000000 4.000000 1.000000
#> p>          0.740000  0.96000 0.0800000 0.2000000  0.840000 0.040000 0.480000
#> p>=         0.740000  0.96000 0.3800000 1.0000000  0.860000 0.120000 0.880000
#>                120C       210       300
#> max        7.000000 15.000000 13.000000
#> perc.upper 6.000000 14.000000 13.000000
#> mean       2.280000  7.260000  7.160000
#> median     2.000000  6.000000  7.000000
#> perc.lower 0.000000  1.000000  4.000000
#> min        0.000000  1.000000  4.000000
#> sd         1.714762  3.218632  2.501918
#> obs        4.000000 10.000000  7.000000
#> p>         0.100000  0.160000  0.340000
#> p>=        0.260000  0.260000  0.560000

### The mixed triad census for co-evolution of one-mode and two-mode networks:
actors <- as_nodeset_rsiena(50, nodeSetName="actors")
activities <- as_nodeset_rsiena(20, nodeSetName="activities")
onemodenet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)),
                nodeSet="actors")
# Not meaningful, just for example:
twomodenet <- as_dependent_rsiena(
                array(c(s502[1:50, 1:20], s503[1:50, 1:20]), dim=c(50, 20, 2)),
                type= "bipartite", nodeSet=c("actors", "activities"))
twodata <- make_data_rsiena(onemodenet, twomodenet,
                nodeSets=list(actors, activities))
twoeff <- make_specification(twodata)
twoeff <- set_effect(twoeff, outActIntn, depvar="onemodenet",
                covar1="twomodenet")
#>   effectNumber effectName                                    shortName  include
#> 1 300          onemodenet: outdeg.^(1/2) twomodenet activity outActIntn TRUE   
#>   fix   test  initialValue parm
#> 1 FALSE FALSE          0   2   
twoeff <- set_effect(twoeff, outActIntn, depvar="twomodenet",
                covar1="onemodenet")
#>   effectNumber effectName                                      shortName 
#> 1 477          twomodenet: outdegree^(1/2) onemodenet activity outActIntn
#>   include fix   test  initialValue parm
#> 1 TRUE    FALSE FALSE          0   2   
twoeff <- set_effect(twoeff, from, depvar="onemodenet", covar1="twomodenet")
#>   effectNumber effectName                                shortName include
#> 1 324          onemodenet: from twomodenet agreement (0) from      TRUE   
#>   fix   test  initialValue parm
#> 1 FALSE FALSE          0   0   
twoeff <- set_effect(twoeff, to, depvar="twomodenet", covar1="onemodenet")
#>   effectNumber effectName                          shortName include fix  
#> 1 507          twomodenet: onemodenet to agreement to        TRUE    FALSE
#>   test  initialValue parm
#> 1 FALSE          0   0   
twoeff
#>   name       effectName                                      include fix  
#> 1 onemodenet basic rate parameter onemodenet                 TRUE    FALSE
#> 2 onemodenet onemodenet: outdegree (density)                 TRUE    FALSE
#> 3 onemodenet onemodenet: reciprocity                         TRUE    FALSE
#> 4 onemodenet onemodenet: outdeg.^(1/2) twomodenet activity   TRUE    FALSE
#> 5 onemodenet onemodenet: from twomodenet agreement (0)       TRUE    FALSE
#> 6 twomodenet basic rate parameter twomodenet                 TRUE    FALSE
#> 7 twomodenet twomodenet: outdegree (density)                 TRUE    FALSE
#> 8 twomodenet twomodenet: outdegree^(1/2) onemodenet activity TRUE    FALSE
#> 9 twomodenet twomodenet: onemodenet to agreement             TRUE    FALSE
#>   test  initialValue parm
#> 1 FALSE    4.69604   0   
#> 2 FALSE   -1.48852   0   
#> 3 FALSE    0.00000   0   
#> 4 FALSE    0.00000   2   
#> 5 FALSE    0.00000   0   
#> 6 FALSE    1.40260   0   
#> 7 FALSE   -1.51053   0   
#> 8 FALSE    0.00000   2   
#> 9 FALSE    0.00000   0   
# Shorter phases 2 and 3, just for example:

twoalgo <- set_algorithm_saom(nsub=1, n3=50, seed=1291)
(ans <- siena(twodata, effects=twoeff, control_algo=twoalgo,
                returnDeps=TRUE, silent=TRUE, batch=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                                           Estimate   Standard   Convergence 
#>                                                                        Error      t-ratio   
#>   1. rate basic rate parameter onemodenet                  5.3184  ( 2.5161   )   -0.1215   
#>   2. eval onemodenet: outdegree (density)                 -2.3863  ( 0.2614   )   -0.2633   
#>   3. eval onemodenet: reciprocity                          2.3042  ( 0.3280   )   -0.1978   
#>   4. eval onemodenet: outdeg.^(1/2) twomodenet activity   -0.0262  ( 0.3539   )    0.1594   
#>   5. eval onemodenet: from twomodenet agreement (0)        1.4464  ( 0.7503   )   -0.1428   
#>   6. rate basic rate parameter twomodenet                  1.3539  ( 0.5894   )   -0.1526   
#>   7. eval twomodenet: outdegree (density)                 -3.1193  ( 1.1664   )   -0.1093   
#>   8. eval twomodenet: outdegree^(1/2) onemodenet activity  3.6535  ( 2.9641   )   -0.0712   
#>   9. eval twomodenet: onemodenet to agreement              1.6844  ( 0.7461   )   -0.1061   
#> 
#> Overall maximum convergence ratio:    0.3902 
#> 
#> 
#> Total of 340 iteration steps.
#> 
(gof.two <- test_gof(ans, mixedTriadCensus,
                varName=c("onemodenet", "twomodenet"), verbose=TRUE))
#> Detected 50 iterations and 1 group.
#> Calculating auxiliary statistics for period  1 .
#>   Period 1
#>   > Completed  50  calculations
#> 
#> Siena Goodness of Fit ( mixedTriadCensus ), all periods
#> =====
#> Monte Carlo Mahalanobis distance test p-value:  0.22 
#> **Note: Only 9 statistics are necessary in the auxiliary function.
#> -----
#> One tailed test used  (i.e. estimated probability of greater distance than observation).
#> -----
#> Calculated joint MHD = ( 11.5 ) for current model.
plot(gof.two, center=TRUE, scale=TRUE)


if (FALSE) { # \dontrun{
### Here come some useful functions for building your own auxiliary statistics:
### First an extraction function.

# igraphNetworkExtraction extracts simulated and observed networks
# from the results of a siena run.
# It returns the network as an edge list of class "graph"
# according to the igraph package.
# Ties for ordered pairs with a missing value for wave=period or period+1
# are zeroed;
# note that this also is done in RSiena for calculation of target statistics.
# However, changing structurally fixed values are not taken into account.
igraphNetworkExtraction <- function(i, data, sims, period, groupName, varName) {
  require(igraph)
  dimsOfDepVar <- attr(data[[groupName]]$depvars[[varName]], "netdims")[1]
  missings <- is.na(data[[groupName]]$depvars[[varName]][,,period]) |
    is.na(data[[groupName]]$depvars[[varName]][,,period+1])
  if (is.null(i)) {
    # test_gof wants the observation:
    original <- data[[groupName]]$depvars[[varName]][,,period+1]
    original[missings] <- 0
  returnValue <- graph_from_adjacency_matrix(original) 
  }
  else
  {
    missings <- graph_from_adjacency_matrix(missings)
    #test_gof wants the i-th simulation:
    returnValue <- difference(
      make_empty_graph(dimsOfDepVar) +
        edges(t(sims[[i]][[groupName]][[varName]][[period]][,1:2])),
      missings)
  }
  returnValue
}

### Then some auxiliary statistics.

# GeodesicDistribution calculates the distribution of non-directed
# geodesic distances; see ?sna::geodist
# The default for \code{levls} reflects that
# geodesic distances larger than 5 do not differ appreciably
# with respect to interpretation.
# Note that the levels of the result are named;
# these names are used in the \code{plot} method.
GeodesicDistribution <- function (i, data, sims, period, groupName,
  varName, levls=c(1:5,Inf), cumulative=TRUE, ...) {
  x <- networkExtraction(i, data, sims, period, groupName, varName)
  require(network)
  require(sna)
  a <- sna::geodist(symmetrize(x))$gdist
  if (cumulative)
  {
    gdi <- sapply(levls, function(i){ sum(a<=i) })
  }
  else
  {
    gdi <- sapply(levls, function(i){ sum(a==i) })
  }
  names(gdi) <- as.character(levls)
  gdi
}

# Holland and Leinhardt Triad Census from sna; see ?sna::triad.census.
# For undirected networks, call this with levls=1:4
TriadCensus.sna <- function(i, data, sims, period, groupName,
                            varName, levls=1:16){
  unloadNamespace("igraph") # to avoid package clashes
  require(network)
  require(sna)
  x <- networkExtraction(i, data, sims, period, groupName, varName)
  if (network.edgecount(x) <= 0){x <- symmetrize(x)}
  # because else triad.census(x) will lead to an error
  tc <- sna::triad.census(x)[levls]
  # names are transferred automatically
  tc
}

# Holland and Leinhardt Triad Census from igraph; see ?igraph::triad_census.
TriadCensus.i <- function(i, data, sims, period, groupName, varName){
  unloadNamespace("sna") # to avoid package clashes
  require(igraph)
  x <- igraphNetworkExtraction(i, data, sims, period, groupName, varName)
# suppressWarnings is used because else warnings will be generated
# when a generated network happens to be symmetric.
  setNames(suppressWarnings(triad_census(x)),
        c("003", "012", "102", "021D","021U", "021C", "111D", "111U",
          "030T", "030C", "201",  "120D", "120U", "120C", "210", "300"))
}

# CliqueCensus calculates the distribution of the clique census
# of the symmetrized network; see ?sna::clique.census.
CliqueCensus<-function (i, obsData, sims, period, groupName,
                        varName, levls = 1:5){
  require(sna)
  x <- networkExtraction(i, obsData, sims, period, groupName, varName)
  cc0 <- sna::clique.census(x, mode='graph', tabulate.by.vertex = FALSE,
    enumerate=FALSE)[[1]]
  cc <- 0*levls
  names(cc) <- as.character(levls)
  levels.used <- as.numeric(intersect(names(cc0), names(cc)))
  cc[levels.used] <- cc0[levels.used]
  cc
}

# Distribution of Bonacich eigenvalue centrality; see ?igraph::eigen_centrality.
EigenvalueDistribution <- function (i, data, sims, period, groupName,
                   varName, levls=c(seq(0,1,by=0.125)), cumulative=TRUE){
  require(igraph)
  x <- igraphNetworkExtraction(i, data, sims, period, groupName, varName)
  a <- igraph::eigen_centrality(x)$vector
  a[is.na(a)] <- Inf
  lel <- length(levls)
  if (cumulative)
  {
    cdi <- sapply(2:lel, function(i){sum(a<=levls[i])})
  }
  else
  {
    cdi <- sapply(2:lel, function(i){
      sum(a<=levls[i]) - sum(a <= levls[i-1])})
  }
  names(cdi) <- as.character(levls[2:lel])
  cdi
}

## Finally some examples
## of the three auxiliary statistics constructed above.
mynet1 <- as_dependent_rsiena(array(c(s501, s502, s503), dim=c(50, 50, 3)))
mybeh <- as_dependent_rsiena(s50a, type="behavior")
mydata <- make_data_rsiena(mynet1, mybeh)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, list(transTrip, cycle3))
myeff <- set_effect(myeff, outdeg, depvar="mybeh", covar1="mynet1")
myeff <- set_effect(myeff,  outdeg, depvar="mybeh", covar1="mynet1")
# Shorter phases 2 and 3, just for example:
myalgo <- set_algorithm_saom(nsub=1, n3=100, seed=1291)
(ans2 <- siena(mydata, effects=myeff, control_algo=myalgo,
           returnDeps=TRUE, batch=TRUE))
gofc <- test_gof(ans2, EigenvalueDistribution, varName="mynet1",
  verbose=TRUE, join=TRUE)
plot(gofc)
descriptives(gofc, showAll=TRUE)

goftc <- test_gof(ans2, TriadCensus, varName="mynet1",
           verbose=TRUE, join=TRUE)
plot(goftc, center=TRUE, scale=TRUE)
# For this type of auxiliary statistics
# it is advisable in the plot to center and scale.
# note the keys at the x-axis; these names are given by sna::triad.census
descriptives(goftc)
round(descriptives(goftc))

gofgd <- test_gof(ans2, GeodesicDistribution, varName="mynet1",
           verbose=TRUE, join=TRUE, cumulative=FALSE)
plot(gofgd)
# and without infinite distances:
gofgdd <- test_gof(ans2, GeodesicDistribution, varName="mynet1",
           verbose=TRUE, join=TRUE, levls=1:7, cumulative=FALSE)
plot(gofgdd)
} # }
```
