# Function to assess effect sizes for `siena` results

The function `interpret_size` computes various effect sizes for
Stochastic Actor-oriented Models. It computes estimates of the
semi-standardized parameters treated in Section 6.5.1 of Snijders and
Steglich (2026), based on the within-ego standard deviations of change
statistics; the entropy-based degrees of certainty of Snijders (2004),
treated in Section 6.5.3 of Snijders and Steglich (2026); and the
relative importance of effects according to the measure proposed in
Section 3.1 of Indlekofer and Brandes (2013).  
The return object is of class `siena_sizes`.

## Usage

``` r
# S3 method for class 'sienaFit'
interpret_size(x, data, getChangeStats=FALSE, ...)
# S3 method for class 'siena_sizes'
print(x, ...)
# S3 method for class 'siena_sizes'
summary(object, ...)
# S3 method for class 'siena_sizes'
plot(x, depvar=NULL, actors=NULL, col=NULL, 
              addPieChart=FALSE, radius=1, width=NULL, height=NULL, 
              legend=TRUE, legendColumns=NULL, legendHeight=NULL,
              cex.legend = NULL, cex.names = NULL,...)
```

## Arguments

- x:

  for `interpret_size.sienaFit`: a `sienaFit` object, resulting from a
  call of
  [`siena`](https://stocnet.github.io/rsiena/reference/siena.md);  
  for `print.siena_sizes` and `plot.siena_sizes`: a `siena_sizes` object
  resulting from a call to `interpret_size`.

- object:

  a `siena_sizes` object resulting from a call to `interpret_size`.

- data:

  `siena` data object representing the analyzed data and resulting from
  a call to
  [`make_data_rsiena`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md).

- getChangeStats:

  Boolean: If `TRUE`, an arrays of change statistics and a list of
  toggle probabilities are added to the `interpret_size` object.

- actors:

  vector of integers: set of actors to be included in the plot; if
  `NULL`, all actors.

- depvar:

  string: name of the dependent variable; if `NULL`, the first dependent
  variabe in the data set.

- col:

  Colors used in the plot. If `col=NULL` a default color scheme is used.

- addPieChart:

  Boolean: If `TRUE`, pie charts of aggregated relative importances for
  the complete set of actors will be added to the plot.

- radius:

  Radius of pie charts. Only effective if `addPieCharts = TRUE`.

- width:

  Width of the plot. If `width=NULL` a default value is used.

- height:

  Height of the plot. If `height=NULL` a default value is used.

- legend:

  Boolean: if `TRUE` a legend is added to the plot. `x$effectNames` are
  used as labels.

- legendColumns:

  Number of columns in legend. If `legendColumns=NULL` a default value
  is used. Only effective if `legend=TRUE`.

- legendHeight:

  Height of legend. If `legendHeight=NULL` a default value is used. Only
  effective if `legend=TRUE`.

- cex.legend:

  Specifies the relative font size of legend labels.

- cex.names:

  Specifies the relative font size of bar graph labels.

- ...:

  Other arguments.

## Details

`interpret_size` works only for estimation by the Method of Moments
using
[`modelType`](https://stocnet.github.io/rsiena/reference/set_algorithm_saom.md)
1 (directed networks) or 2 ('forcing' model for non-directed networks).
For dependent behavior variables, `behModelType=1` ('standard') is
assumed. It does not yet work for endowment or creation effects (i.e.,
included effects have to be of type `eval` or `rate`) and also not for
models with interaction effects. For two-mode (bipartite) networks as
dependent variables, it works only if the number of second-mode nodes is
less than the number of actors.

If there are any missing tie values in the network data set, they are
imputed by initial zeros and Last Observation Carried Forward.
Structural zeros and ones are replaced by `NA` and treated as impossible
choices in the probability vectors and ignored in the standard
deviations; but the change statistics for these dyads still are given in
`changeStatistics` (if requested).

The averages reported in the components `sigmas` (average across actors)
and `meansigmas` (average across waves) are obtained by averaging at the
variance level and then taking square roots.

If `getChangeStats=TRUE`, the arrays of change statistics and toggle
probabilities are stored in the created object.

The `print` method prints a table of estimates with their *p*-values,
the semi-standardized parameter estimates, and the degrees of
certainty.  
The `summary` method prints also the standard deviations of the change
statistics and the expected relative importances.  
The `plot` method plots the expected relative importances.

## Value

`interpret_size` returns an object of class `siena_sizes`. This is a
list of which the first elements are each for one dependent variable.

Each component that is a list for one dependent variable is itself a
list with the following components. For the components referred to below
as lists, these are lists corresponding to the observation moments.

- \- `dependentVariable`:

  the name of the corresponding dependent variable.

- \- `effectNames`:

  the names of considered effects.

- \- `RIActors`:

  a list that contains the expected relative importances of effects for
  each potential actor decision at observation moments. This is
  equation (3) in Indlekofer and Brandes (2013).

- \- `expectedRI`:

  a list that contains the expected relative importances of effects
  aggregated over all actors for each network observation. These are the
  averages of the actor related values in `RIActors`. This is
  equation (4) in Indlekofer and Brandes (2013).

- \- `IActors`:

  a list that contains the expected importances of effects for each
  potential actor decision at observation moments. This is the numerator
  of equation (3) in Indlekofer and Brandes (2013).

- \- `expectedI`:

  a list that contains the expected importances of effects aggregated
  over all actors in each observation. More precisely, it contains the
  averages of the actor related values in `IActors`.

- \- `absoluteSumActors`:

  a list that contains the sum of the (unstandardized) L1-differences
  calculated for each potential actor decision at observation moments.
  This is the denominator of equation (3) in Indlekofer and Brandes
  (2013).

- \- `RHActors`:

  a list that contains the degree of certainty, also called degree of
  determination, in the potential ministep taken by an actor at the
  observation moments; this is R_H(i,beta,x) of formula (6.14) in
  Snijders and Steglich (2026) and R_H(i,x) of formula (6) in Snijders
  (2004). The mean over actors of these degrees of certainty, given by
  formula (6.15) in Snijders and Steglich (2026), is printed by the
  `print` method for `interpret_size` objects.

- \- `sigma`:

  a list of effects by ego matrices of the values of the within-ego
  standard deviations of the change statistics. These are the square
  roots of formula (6.8) in Snijders and Steglich (2026).

- \- `sigmas`:

  effects by wave matrices of averages (see above for how this is done;
  across actors) of `sigma`.

- \- `meansigmas`:

  average (see above for how this is done) over waves of `sigmas`.

- \- `changeStatistics`:

  a list of arrays (effects by choices by egos) containing, for each
  observation wave, the values of the change statistics for making this
  choice, where for one-mode networks the choice is defined by the
  alters with alter=ego referring to 'no change', for two-mode networks
  the choice is defined by the second-mode nodes with the last choice
  referring to 'no change', and for behavior the choice is defined as
  going down, staying constant, or going up; this output is produced
  only if `getChangeStats=TRUE`.

- \- `toggleProbabilities`:

  an array (egos by choices by waves), where "choices" are as directly
  above, giving the choice probabilities of ego in a ministep, when the
  data are as in this wave; this output is produced only if
  `getChangeStats=TRUE`.

## References

Indlekofer, N. and Brandes, U. (2013), Relative Importance of Effects in
Stochastic Actor-oriented Models. *Network Science*, **1**, 278–304.

Snijders, T.A.B. (2004), Explained Variation in Dynamic Network Models.
*Mathematics and Social Sciences*, **168**, 31–41.

Snijders, Tom A.B., and Steglich, Christian (2026), Stochastic
Actor-Oriented Models for Longitudinal Networks, *Cambridge University
Press*.

## Author

Tom Snijders, Daniel Gotthardt, Natalie Indlekofer

## Examples

``` r
myalgo <- set_algorithm_saom(nsub=1, n3=50, seed=1293)
mynet1 <- as_dependent_rsiena(array(c(tmp3, tmp4), dim=c(32, 32, 2)))
mydata <- make_data_rsiena(mynet1)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, list(density, recip, outAct, inPop))
#>   effectNumber effectName            shortName include fix   test  initialValue
#> 1  11          outdegree (density)   density   TRUE    FALSE FALSE   -0.56039  
#> 2  14          reciprocity           recip     TRUE    FALSE FALSE    0.00000  
#> 3  77          indegree - popularity inPop     TRUE    FALSE FALSE    0.00000  
#> 4 114          outdegree - activity  outAct    TRUE    FALSE FALSE    0.00000  
#>   parm
#> 1 0   
#> 2 0   
#> 3 0   
#> 4 0   
(myeff <- set_effect(myeff, reciAct, parameter=1))
#>   effectNumber effectName                  shortName include fix   test 
#> 1 129          rec.degree^(1/1) - activity reciAct   TRUE    FALSE FALSE
#>   initialValue parm
#> 1          0   1   
#>   effectName                  include fix   test  initialValue parm
#> 1 basic rate parameter mynet1 TRUE    FALSE FALSE    4.80941   0   
#> 2 outdegree (density)         TRUE    FALSE FALSE   -0.56039   0   
#> 3 reciprocity                 TRUE    FALSE FALSE    0.00000   0   
#> 4 indegree - popularity       TRUE    FALSE FALSE    0.00000   0   
#> 5 outdegree - activity        TRUE    FALSE FALSE    0.00000   0   
#> 6 rec.degree^(1/1) - activity TRUE    FALSE FALSE    0.00000   1   
ans <- siena(mydata, effects=myeff, control_algo=myalgo, batch=TRUE)
RI <- interpret_size(ans, mydata)
RI
#>   effect                             par.            s.e.           p  
#> 1 outdegree (density)              -2.0154    **    0.7803        0.010
#> 2 reciprocity                       2.0808    .     1.1055        0.060
#> 3 indegree - popularity             0.0491          0.0883        0.58 
#> 4 outdegree - activity              0.0546          0.0462        0.24 
#> 5 rec.degree^(1/1) - activity      -0.0344          0.1497        0.82 
#> 
#> Signif. codes:  '.'  p < 0.1; '*' p < 0.05; '**' p < 0.01; '***' p < 0.001. 
#> 
#> ****    Dependent variable  mynet1                            **** 
#> 
#>  Observation moments:
#>                                       period 1   overall
#> 
#> Semi-standardized parameter estimates:
#> 
#>   1. eval outdegree (density)         -1.2283    -1.2283   
#>   2. eval reciprocity                  0.6862     0.6862   
#>   3. eval indegree - popularity        0.1528     0.1528   
#>   4. eval outdegree - activity         0.5307     0.5307   
#>   5. eval rec.degree^(1/1) - activity -0.1059    -0.1059   
#> 
#> sigma (average within-ego standard deviation of change statistics):
#> 
#>   1. eval outdegree (density)          0.6095     0.6095   
#>   2. eval reciprocity                  0.3298     0.3298   
#>   3. eval indegree - popularity        3.1138     3.1138   
#>   4. eval outdegree - activity         9.7269     9.7269   
#>   5. eval rec.degree^(1/1) - activity  3.0804     3.0804   
#> 
#> R_H ('degree of certainty')           0.1383     0.1383   
# average within-ego standard deviations of change statistics by wave:
RI[["mynet1"]]$sigmas
#>              [,1]
#> density 0.6094848
#> recip   0.3297650
#> inPop   3.1138308
#> outAct  9.7269164
#> reciAct 3.0803923
# sigma averaged over waves:
RI[["mynet1"]]$meansigmas
#>   density     recip     inPop    outAct   reciAct 
#> 0.6094848 0.3297650 3.1138308 9.7269164 3.0803923 
# to get the change statistics:
RI.cs <- interpret_size(ans, mydata, getChangeStats=TRUE)
# For the network at the first wave, the dimensions of the change statistics:
dim(RI.cs[["mynet1"]]$changeStatistics[[1]])
#> [1]  5 32 32
# E.g., the change statistics for the first actor (note the 0 first column):
RI.cs[["mynet1"]]$changeStatistics[[1]][,1,]
#>         [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10] [,11] [,12] [,13]
#> density    0    1    1    1    1    1    1    1    1     1    -1    -1     1
#> recip      0    0    0    0    0    0    0    0    1     0    -1     0     0
#> inPop      0    4    4    4    4    4    4    4    4     4    -3    -3     4
#> outAct     0    5    1   11    3    9    1   13    1    21    -1    -7     1
#> reciAct    0    2    0    0    1    2    0    4    1     6    -1    -1     0
#>         [,14] [,15] [,16] [,17] [,18] [,19] [,20] [,21] [,22] [,23] [,24] [,25]
#> density     1     1     1     1     1     1     1     1    -1     1     1     1
#> recip       0     0     0     0     0     0     0     0     0     0     0     0
#> inPop       4     4     4     4     4     4     4     4    -3     4     4     4
#> outAct      1    39    17    15     1    11     1    11   -19    13     9     5
#> reciAct     0     3     3     4     0     3     0     0    -4     2     1     2
#>         [,26] [,27] [,28] [,29] [,30] [,31] [,32]
#> density     1     1     1     1     1     1     1
#> recip       0     0     0     0     0     0     0
#> inPop       4     4     4     4     4     4     4
#> outAct      1     1    11    11     1     9     7
#> reciAct     0     0     2     2     0     4     2
# semi-standardized parameters by wave:
ans$theta * RI[["mynet1"]]$meansigmas
#>           coef 
#> density -1.2283
#> recip    0.6862
#> inPop    0.1528
#> outAct   0.5307
#> reciAct -0.1059
if (FALSE) { # \dontrun{
plot(RI, addPieChart=TRUE)
plot(RI, actors=1:20, addPieChart=TRUE, radius=1.08)
} # }
# For two dependent variables:
myalgo <- set_algorithm_saom(nsub=1, n3=50, seed=1293)
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mybeh <- as_dependent_rsiena(s50a[,2:3], type="behavior")
mydata2 <- make_data_rsiena(mynet2, mybeh)
myeff2 <- make_specification(mydata2)
myeff2 <- set_effect(myeff2, list(density, recip, transTies))
#>   effectNumber effectName          shortName include fix   test  initialValue
#> 1 12           outdegree (density) density   TRUE    FALSE FALSE   -1.44421  
#> 2 15           reciprocity         recip     TRUE    FALSE FALSE    0.00000  
#> 3 44           transitive ties     transTies TRUE    FALSE FALSE    0.00000  
#>   parm
#> 1 0   
#> 2 0   
#> 3 0   
myeff2 <- set_effect(myeff2, avAlt, depvar="mybeh", covar1="mynet2")
#>   effectNumber effectName          shortName include fix   test  initialValue
#> 1 588          mybeh average alter avAlt     TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
ans2 <- siena(mydata2, effects=myeff2, control_algo=myalgo, batch=TRUE)
# Use only the parameters for the evaluation function:
(theta.eval <- coef(ans2, dropRates=TRUE))
#>                         coef 
#> outdegree (density)   -3.1823
#> reciprocity            2.8628
#> transitive ties        1.3575
#> mybeh linear shape     0.6183
#> mybeh quadratic shape -0.9281
#> mybeh average alter    1.7326
RI <- interpret_size(ans2, data=mydata2)
RI
#>   effect                       par.            s.e.           p   
#> 1 outdegree (density)        -3.1823    ***   0.3126        <0.001
#> 2 reciprocity                 2.8628    ***   0.3991        <0.001
#> 3 transitive ties             1.3575    **    0.4201        0.001 
#> 4 mybeh linear shape          0.6183          1.5273        0.69  
#> 5 mybeh quadratic shape      -0.9281          1.1306        0.41  
#> 6 mybeh average alter         1.7326          2.9608        0.56  
#> 
#> Signif. codes:  '.'  p < 0.1; '*' p < 0.05; '**' p < 0.01; '***' p < 0.001. 
#> 
#> ****    Dependent variable  mynet2                      **** 
#> 
#>  Observation moments:
#>                                 period 1   overall
#> 
#> Semi-standardized parameter estimates:
#> 
#>   1. eval outdegree (density)  -1.4023    -1.4023   
#>   2. eval reciprocity           0.6168     0.6168   
#>   3. eval transitive ties       0.6252     0.6252   
#> 
#> sigma (average within-ego standard deviation of change statistics):
#> 
#>   1. eval outdegree (density)   0.4406     0.4406   
#>   2. eval reciprocity           0.2154     0.2154   
#>   3. eval transitive ties       0.4605     0.4605   
#> 
#> R_H ('degree of certainty')     0.4752     0.4752   
#> 
#> ****    Dependent variable  mybeh                       **** 
#> 
#>  Observation moments:
#>                                 period 1   overall
#> 
#> Semi-standardized parameter estimates:
#> 
#>   1. eval mybeh linear shape     0.5833     0.5833   
#>   2. eval mybeh quadratic shape -1.7717    -1.7717   
#>   3. eval mybeh average alter    1.4515     1.4515   
#> 
#> sigma (average within-ego standard deviation of change statistics):
#> 
#>   1. eval mybeh linear shape     0.9434     0.9434   
#>   2. eval mybeh quadratic shape  1.9090     1.9090   
#>   3. eval mybeh average alter    0.8378     0.8378   
#> 
#> R_H ('degree of certainty')     0.3255     0.3255   
if (FALSE) { # \dontrun{
plot(RI, col = c("red", "green"), legend=FALSE)
plot(RI, addPieChart = TRUE, legendColumns=2)
} # }
```
