# A function to update the initial values of the parameters, and a function to update an effects object.

`update_theta` copies the final values of the parameter estimates for
any matching selected effects from a
[`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
object to a Siena effects object.  
`update_specification` includes in a Siena effects object a set of
effects that are included in another effects object.  
The functions `update_theta` and `updateTheta(..., onestep=FALSE, ...)`
are identical;  
the same holds for `update_specification` and `updateSpecification`. The
first of these names are preferred, the others are kept for backward
compatibility.

## Usage

``` r
# S3 method for class 'sienaEffects'
update_theta(x, prevAns, varName=NULL,
         onestep=FALSE, keepUnchanged=0, r=1, ...)
# S3 method for class 'sienaEffects'
update_specification(x, effects.from,
         effects.extra=NULL, name.to=NULL, name.from=NULL, ...)

updateTheta(effects, prevAns, varName=NULL)
updateSpecification(effects.to, effects.from,
         effects.extra=NULL, name.to=NULL, name.from=NULL)
```

## Arguments

- x:

  Object of class
  [`sienaEffects`](https://stocnet.github.io/rsiena/reference/make_specification.md).

- prevAns:

  Object of class
  [`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  as returned by
  [`siena07`](https://stocnet.github.io/rsiena/reference/siena.md).

- varName:

  Character string or vector of character strings; is this is not
  `NULL`, the update will only applied to this dependent variable /
  these dependent variables.

- effects.to:

  Object of class
  [`sienaEffects`](https://stocnet.github.io/rsiena/reference/make_specification.md).

- effects.from:

  Object of class
  [`sienaEffects`](https://stocnet.github.io/rsiena/reference/make_specification.md).

- effects.extra:

  Object of class
  [`sienaEffects`](https://stocnet.github.io/rsiena/reference/make_specification.md).

- name.to:

  Character string, name of dependent variable in `object.to`.

- name.from:

  Character string, name of dependent variable in `object.from`.

- effects:

  Object of class
  [`sienaEffects`](https://stocnet.github.io/rsiena/reference/make_specification.md).

- onestep:

  Boolean: whether to change the initial value to the one-step estimate
  in `prevAns`. Only possible if there are some fixed-and-tested effects
  in `prevAns`.

- keepUnchanged:

  If `onestep`: integer or integer vector indicating the numbers of
  effects (as numbered in `prevAns`) to be kept constant in the one-step
  estimate. If 0, none will be kept constant.

- r:

  Real number, preferably in `(0.1]`.

- ...:

  Additional arguments, not used now.

## Details

For `update_theta`:  
The initial values of any selected effects in the input effects object
which match an effect estimated in `prevAns` will be updated and set to
the parameter estimates obtained in `prevAns`. If `varName` is not
`NULL`, this update is restricted to effects for the dependent
variable/s specified by `varName`.  
If `onestep=TRUE`, the updated initial values will be the one-step
estimate from the estimates in `prevAns`; in this one-step estimate the
parameters in `keepUnchanged` are kept constant at the estimated value
in `prevAns`. The one-step change will be multiplied by `r`.  
If the previous run was conditional, the estimated rate parameters for
the dependent variable on which the run was conditioned are added to the
final value of theta.  
`keepUnchanged` is in principle unrelated to which parameters are fixed
in `prevAns`.  
If `onestep=TRUE`, then `prevAns` should have been obtained using
effects object `x`.  
For `update_specification`:  
The effects included in `effects.from` are also included in `x` (for
`update_specification`), respectively `effects.to` (for
`updateSpecification`); if `name.to` and/or `name.from` is specified,
this is restricted to effects for those dependent variables.  
If `effects.from` contains interaction effects, the corresponding main
effects will be looked for in `effects.from`; if they are not found
there, they will be looked for in `effects.extra`. It is not guaranteed
that this will be successful. For `effects.extra`, it is best to use an
effects object constructed for the same data set as `effects.from`, and
by the same version of RSiena.

## Value

Updated effects object.

## Note

Using `update_theta` explicitly before calling
[`siena`](https://stocnet.github.io/rsiena/reference/siena.md) rather
than using it via the argument `prevAns` of
[`siena`](https://stocnet.github.io/rsiena/reference/siena.md) will not
permit the use of the previous derivative matrix for option `Dolby`. In
most cases, using
[`siena`](https://stocnet.github.io/rsiena/reference/siena.md) with
`prevAns` will therefore be more efficient; but sometimes the use of
`update_theta` gives better results.

## References

See <https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Ruth Ripley, Tom A.B. Snijders

## See also

[`siena`](https://stocnet.github.io/rsiena/reference/siena.md),
[`estimate_onestep`](https://stocnet.github.io/rsiena/reference/siena.md),
[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md)

## Examples

``` r
## For updateTheta:
mynet1 <- as_dependent_rsiena(array(c(tmp3, tmp4), dim=c(32, 32, 2)))
mydata <- make_data_rsiena(mynet1)
myeff1 <- make_specification(mydata)
myeff1 <- set_effect(myeff1, transTrip)
#>   effectNumber effectName          shortName include fix   test  initialValue
#> 1 20           transitive triplets transTrip TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
myeff1 <- set_effect(myeff1, inPop)
#>   effectNumber effectName            shortName include fix   test  initialValue
#> 1 77           indegree - popularity inPop     TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
myeff1 <- set_effect(myeff1, outAct, test=TRUE, fix=TRUE)
#>   effectNumber effectName           shortName include fix  test initialValue
#> 1 114          outdegree - activity outAct    TRUE    TRUE TRUE          0  
#>   parm
#> 1 0   
myalgo <- set_algorithm_saom(nsub=1, n3=100, seed=1291)
(ans <- siena(mydata, effects=myeff1, control_algo=myalgo,
                                          batch=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                 Estimate   Standard   Convergence 
#>                                              Error      t-ratio   
#> 
#> Rate parameters: 
#>   0       Rate parameter         3.1681  ( 0.5071   )             
#> 
#> Other parameters: 
#>   1. eval outdegree (density)   -1.1383  ( 0.4863   )   -0.0263   
#>   2. eval reciprocity            1.3285  ( 0.4605   )   -0.0321   
#>   3. eval transitive triplets    0.3622  ( 0.0827   )    0.0510   
#>   4. eval indegree - popularity -0.1229  ( 0.0955   )   -0.0279   
#>   5. eval outdegree - activity   0.0000  (     NA   )    0.3838   
#> 
#> Overall maximum convergence ratio:    0.1613 
#> 
#> 
#> Score test for 1 parameter:
#> chi-squared = 0.66, p = 0.4155.
#> 
#> Total of 380 iteration steps.
#> 
ans$theta
#>        coef 
#> [1,] -1.1383
#> [2,]  1.3285
#> [3,]  0.3622
#> [4,] -0.1229
#> [5,]  0.0000
(myeff <- update_theta(myeff1, ans))
#>   effectName                  include fix   test  initialValue parm
#> 1 basic rate parameter mynet1 TRUE    FALSE FALSE    3.16815   0   
#> 2 outdegree (density)         TRUE    FALSE FALSE   -1.13827   0   
#> 3 reciprocity                 TRUE    FALSE FALSE    1.32848   0   
#> 4 transitive triplets         TRUE    FALSE FALSE    0.36215   0   
#> 5 indegree - popularity       TRUE    FALSE FALSE   -0.12294   0   
#> 6 outdegree - activity        TRUE    TRUE  TRUE     0.00000   0   
(myeff2 <- update_theta(myeff1, ans, onestep=TRUE, freed=5, r=1))
#>   effectName                  include fix   test  initialValue parm
#> 1 basic rate parameter mynet1 TRUE    FALSE FALSE    3.16815   0   
#> 2 outdegree (density)         TRUE    FALSE FALSE   -0.96972   0   
#> 3 reciprocity                 TRUE    FALSE FALSE    1.11414   0   
#> 4 transitive triplets         TRUE    FALSE FALSE    0.41371   0   
#> 5 indegree - popularity       TRUE    FALSE FALSE   -0.12112   0   
#> 6 outdegree - activity        TRUE    TRUE  TRUE    -0.01989   0   
(ans2 <- siena(mydata, effects=myeff2, control_algo=myalgo,
                                          batch=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                 Estimate   Standard   Convergence 
#>                                              Error      t-ratio   
#> 
#> Rate parameters: 
#>   0       Rate parameter         3.1704  ( 0.5661   )             
#> 
#> Other parameters: 
#>   1. eval outdegree (density)   -0.9080  ( 0.7712   )   -0.0424   
#>   2. eval reciprocity            1.2244  ( 0.4333   )    0.0511   
#>   3. eval transitive triplets    0.4093  ( 0.0842   )    0.0489   
#>   4. eval indegree - popularity -0.1355  ( 0.1381   )   -0.0078   
#>   5. eval outdegree - activity  -0.0199  (     NA   )    0.0631   
#> 
#> Overall maximum convergence ratio:    0.1472 
#> 
#> 
#> Score test for 1 parameter:
#> chi-squared = 0.05, p = 0.8290.
#> 
#> Total of 380 iteration steps.
#> 
## For updateSpecification:
myeff3 <- make_specification(mydata)
myeff3 <- set_effect(myeff3, outAct)
#>   effectNumber effectName           shortName include fix   test  initialValue
#> 1 114          outdegree - activity outAct    TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
update_specification(myeff3, myeff1)
#>   effectName                  include fix   test  initialValue parm
#> 1 basic rate parameter mynet1 TRUE    FALSE FALSE    4.80941   0   
#> 2 outdegree (density)         TRUE    FALSE FALSE   -0.56039   0   
#> 3 reciprocity                 TRUE    FALSE FALSE    0.00000   0   
#> 4 transitive triplets         TRUE    FALSE FALSE    0.00000   0   
#> 5 indegree - popularity       TRUE    FALSE FALSE    0.00000   0   
#> 6 outdegree - activity        TRUE    TRUE  TRUE     0.00000   0   
```
