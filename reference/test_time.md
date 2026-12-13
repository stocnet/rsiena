# Function to assess and account for time heterogeneity of parameters

Takes a `sienaFit` object estimated by Method of Moments, and tests for
time heterogeneity by the addition of interactions with time dummy
variables at waves `m=2...(M-1)`. The test used is the score-type test
of Schweinberger (2012).

Tests for joint significance, parameter-wise significance, period-wise
significance, individual significance, and one-step estimates of the
unrestricted model parameters are returned in a list.  
`test_time()` and `sienaTimeTest()` are identical functions. The first
name is preferred, the other is kept for backward compatibility.

## Usage

``` r
# S3 method for class 'sienaFit'
test_time(x, effects=NULL,
              excludedEffects=NULL, condition=FALSE, ...)

sienaTimeTest(x, effects=NULL,
              excludedEffects=NULL, condition=FALSE)
```

## Arguments

- x:

  A `sienaFit` object returned by
  [`siena`](https://stocnet.github.io/rsiena/reference/siena.md).

- effects:

  Optional vector of effect numbers to test. Use the numbering on the
  print of the sienaFit object.

- excludedEffects:

  Optional vector of effect numbers for which time heterogeneity is not
  to be tested. Use the numbering on the print of the sienaFit object.

- condition:

  Whether to orthogonalize effect-wise score-type tests and individual
  significance tests against estimated effects and un-estimated dummy
  terms, or just against estimated effects.

- ...:

  For other arguments. Not used currently.

## Details

This test follows the score type test of Schweinberger (2012) as
elaborated by Lospinoso et al. (2011) by using statistics already
calculated at each wave to obtain vectors of partitioned moment
functions corresponding to a restricted model (the model in the
`sienaFit` object; used as null hypothesis) and an unrestricted model
(which contains dummies for waves `m=2...(M-1)`; used as alternative
hypothesis).

`condition=TRUE` leads to a rough-and-easy approximation to controlling
the mentioned tests also for the unestimated effects.

After assessing time heterogeneity, effects objects can be modified by
adding numbers of all or some periods to the `timeDummy` column. This is
facilitated by the
[`includeTimeDummy`](https://stocnet.github.io/rsiena/reference/includeTimeDummy.md)
function. For an effects object in which the `timeDummy` column of some
of the included effects includes some or all period numbers,
interactions of those effects with time dummies for the indicated
periods will also be estimated.

An alternative to the use of
[`includeTimeDummy`](https://stocnet.github.io/rsiena/reference/includeTimeDummy.md)
is to define time-dependent actor covariates (dummy variables or other
functions of wave number that are the same for all actors), include
these in the data set through
[`make_data_rsiena`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md),
and include interactions of other effects with ego effects of these
time-dependent actor covariates by
[`set_interaction`](https://stocnet.github.io/rsiena/reference/set_interaction.md).
This is illustrated in an example below. Using
[`includeTimeDummy`](https://stocnet.github.io/rsiena/reference/includeTimeDummy.md)
is easier; using self-defined interactions with time-dependent variables
gives more control.

If you wish to use this function with `sienaFit` objects that use the
finite differences method of derivative estimation, or which use maximum
likelihood estimation, you must request the derivatives to be returned
by wave using `byWave=TRUE` option in the call of
[`siena07`](https://stocnet.github.io/rsiena/reference/siena.md).

Effects leading to dummy interactions that are collinear with the model
originally fitted, after excluding the effects mentioned, will be
automatically excluded from the time heterogeneity testing.

If `test_time` gives errors that there are too many collinear effects,
run it with a smaller set of effects as specified by the `effects`
parameter. For example, if the model has 40 effects of which the first 8
are rate parameters and therefore uninteresting, and there is such an
error message, try `effects=9:30`; if that still does not work, decrease
the upper limit of 30, if it does work increase it, to find the largest
possible set of effects for which heterogeneity assessment still is
possible; then as a next step try the remaining effects in a similar
way.

Also if the execution is time-consuming, e.g., for a multi-group
`sienaFit` object with many groups and many effects, it can be helpful
to carry out the function in smaller subsets of effects.

## Value

`test_time` returns a list containing many items, including the
following:

- JointTest :

  A chi-squared test for joint significance of the dummies.

- EffectTest :

  A chi-squared test for joint significance across dummies for each
  separate effect.

- GroupTest :

  A chi-squared test for joint significance across dummies; if
  `sienaFit` is a fit for a multi-group object then these refer to each
  group; else they refer to each period.

- IndividualTest :

  A matrix displaying initial estimates, one-step estimates, and
  \\p\\-values for the individual interactions.

## References

J.A. Lospinoso, M. Schweinberger, T.A.B. Snijders, and R.M. Ripley
(2011), Assessing and Accounting for Time Heterogeneity in Stochastic
Actor Oriented Models. *Advances in Data Analysis and Computation*,
**5**, 147–176.

M. Schweinberger (2012), Statistical modeling of network panel data:
Goodness-of-fit. *British Journal of Statistical and Mathematical
Psychology* **65**, 263–281.

## Author

Josh Lospinoso, Tom Snijders

## See also

[`siena`](https://stocnet.github.io/rsiena/reference/siena.md),
[`plot.sienaTimeTest`](https://stocnet.github.io/rsiena/reference/plot.sienaTimeTest.md),
[`includeTimeDummy`](https://stocnet.github.io/rsiena/reference/includeTimeDummy.md)

## Examples

``` r
## Estimate a restricted model
myalgorithm <- set_algorithm_saom(nsub=1, n3=50)
# Short estimation not for practice, just for having a quick demonstration
mynet1 <- as_dependent_rsiena(array(c(s501, s502, s503), dim=c(50, 50, 3)))
mydata <- make_data_rsiena(mynet1)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, transTrip)
#>   effectNumber effectName          shortName include fix   test  initialValue
#> 1 21           transitive triplets transTrip TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
ans <- siena(mydata, effects=myeff, batch=TRUE, control_algo=myalgorithm)

## Conduct the score-type test to assess whether heterogeneity is present.
tt <- test_time(ans)
summary(tt)
#> Joint significance test of time heterogeneity:
#> chi-squared =   3.26, d.f. = 3, p= 0.3534, 
#> where H0: The following parameters are zero:
#>  (1) (*)Dummy2:outdegree (density)
#>  (2) (*)Dummy2:reciprocity
#>  (3) (*)Dummy2:transitive triplets
#> 
#> Individual significance tests and one-step estimators:
#>                               Initial Est. One Step Est. p-Value
#> outdegree (density)           -2.7307      -2.4816        0.0000
#> reciprocity                    2.5174       2.1791        0.0000
#> transitive triplets            0.6193       0.5469        0.0000
#> (*)Dummy2:outdegree (density)  0.0000      -0.3692        0.8420
#> (*)Dummy2:reciprocity          0.0000       0.6755        0.3400
#> (*)Dummy2:transitive triplets  0.0000       0.1033        0.6250
#> 
#> Effect-wise joint significance tests
#> (i.e. each effect across all dummies):
#>                     chi-sq. df p-value
#> outdegree (density)    0.04  1   0.841
#> reciprocity            0.91  1   0.340
#> transitive triplets    0.24  1   0.624
#> 
#> Period-wise joint significance tests
#> (i.e. each period across all parameters):
#>          chi-sq. df p-value
#> Period 1    3.26  3   0.353
#> Period 2    3.26  3   0.353
#> 
#> Use the following indices for plotting:
#>   (1) outdegree (density)
#>   (2) reciprocity
#>   (3) transitive triplets
#> 
#> If you would like to fit time dummies to your model,
#> use the includeTimeDummy function.
#> Type "?test_time" for more information on this output.

## Suppose that we wish to include time dummies.
## Add them in the following way:
myeff <- includeTimeDummy(myeff, recip, transTrip, timeDummy="2")
#>                     name          effectName                  functionName
#> mynet1.obj.eval.2 mynet1         reciprocity   Number of reciprocated ties
#> mynet1.obj.eval.3 mynet1 transitive triplets Number of transitive triplets
#>                   shortName interaction1 interaction2 type basicRate include
#> mynet1.obj.eval.2     recip                           eval     FALSE    TRUE
#> mynet1.obj.eval.3 transTrip                           eval     FALSE    TRUE
#>                   randomEffects   fix  test timeDummy initialValue parm
#> mynet1.obj.eval.2         FALSE FALSE FALSE         2            0    0
#> mynet1.obj.eval.3         FALSE FALSE FALSE         2            0    0
#>                   functionType period rateType untrimmedValue effect1 effect2
#> mynet1.obj.eval.2    objective   <NA>     <NA>              0       0       0
#> mynet1.obj.eval.3    objective   <NA>     <NA>              0       0       0
#>                   effect3 interactionType local setting effectFn statisticFn
#> mynet1.obj.eval.2       0          dyadic  TRUE             NULL        NULL
#> mynet1.obj.eval.3       0                  TRUE             NULL        NULL
#>                   netType groupName group effectNumber
#> mynet1.obj.eval.2 oneMode    Group1     1           15
#> mynet1.obj.eval.3 oneMode    Group1     1           21
ans2 <- siena(mydata, effects=myeff, batch=TRUE, control_algo=myalgorithm)

## Re-assess the time heterogeneity
(tt2 <- test_time(ans2))
#> Joint significance test of time heterogeneity:
#> chi-squared =   2.45, d.f. = 1, p= 0.1173, 
#> where H0: The following parameters are zero:
#>  (1) (*)Dummy2:outdegree (density)

## And so on..

## A demonstration of the plotting facilities, on a larger dataset:
## (Of course pasting these identical sets of three waves after each other
##  in a sequence of six is not really meaningful. It's just a demonstration.)

myalgo <- set_algorithm_saom(nsub=1, n3=50, seed=654)
mynet1 <- as_dependent_rsiena(array(c(s501, s502, s503, s501, s503, s502),
                               dim=c(50, 50, 6)))
mydata <- make_data_rsiena(mynet1)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, list(transTrip, outAct))
#>   effectNumber effectName           shortName include fix   test  initialValue
#> 1  24          transitive triplets  transTrip TRUE    FALSE FALSE          0  
#> 2 118          outdegree - activity outAct    TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
#> 2 0   
myeff <- includeTimeDummy(myeff, density, timeDummy="all")
#>                     name          effectName   functionName shortName
#> mynet1.obj.eval.1 mynet1 outdegree (density) Number of ties   density
#>                   interaction1 interaction2 type basicRate include
#> mynet1.obj.eval.1                           eval     FALSE    TRUE
#>                   randomEffects   fix  test timeDummy initialValue parm
#> mynet1.obj.eval.1          TRUE FALSE FALSE       all    -1.490548    0
#>                   functionType period rateType untrimmedValue effect1 effect2
#> mynet1.obj.eval.1    objective   <NA>     <NA>      -1.490548       0       0
#>                   effect3 interactionType local setting effectFn statisticFn
#> mynet1.obj.eval.1       0          dyadic  TRUE             NULL        NULL
#>                   netType groupName group effectNumber
#> mynet1.obj.eval.1 oneMode    Group1     1           15
myeff <- includeTimeDummy(myeff, recip, timeDummy="2,3,5")
#>                     name  effectName                functionName shortName
#> mynet1.obj.eval.2 mynet1 reciprocity Number of reciprocated ties     recip
#>                   interaction1 interaction2 type basicRate include
#> mynet1.obj.eval.2                           eval     FALSE    TRUE
#>                   randomEffects   fix  test timeDummy initialValue parm
#> mynet1.obj.eval.2         FALSE FALSE FALSE     2,3,5            0    0
#>                   functionType period rateType untrimmedValue effect1 effect2
#> mynet1.obj.eval.2    objective   <NA>     <NA>              0       0       0
#>                   effect3 interactionType local setting effectFn statisticFn
#> mynet1.obj.eval.2       0          dyadic  TRUE             NULL        NULL
#>                   netType groupName group effectNumber
#> mynet1.obj.eval.2 oneMode    Group1     1           18
myeff <- includeTimeDummy(myeff, outAct, timeDummy="4")
#>                      name           effectName              functionName
#> mynet1.obj.eval.37 mynet1 outdegree - activity Sum of squared outdegrees
#>                    shortName interaction1 interaction2 type basicRate include
#> mynet1.obj.eval.37    outAct                           eval     FALSE    TRUE
#>                    randomEffects   fix  test timeDummy initialValue parm
#> mynet1.obj.eval.37         FALSE FALSE FALSE         4            0    0
#>                    functionType period rateType untrimmedValue effect1 effect2
#> mynet1.obj.eval.37    objective   <NA>     <NA>              0       0       0
#>                    effect3 interactionType local setting effectFn statisticFn
#> mynet1.obj.eval.37       0                  TRUE             NULL        NULL
#>                    netType groupName group effectNumber
#> mynet1.obj.eval.37 oneMode    Group1     1          118
if (FALSE) { # \dontrun{
(ansp <- siena(mydata, effects=myeff, control_algo=myalgo, batch=TRUE))
ttp <- test_time(ansp, effects=2:3)
# Using effects=1:4 leads to an informative error message.

## Pairwise plots show
plot(ttp, pairwise=TRUE)
} # }

## Instead of working with includeTimeDummy,
## you can also define time dummies explicitly;
## this may give more control and more clarity:
dum2 <- matrix(c(0,1,0,0,0), nrow=50, ncol=5, byrow=TRUE)
dum3 <- matrix(c(0,0,1,0,0), nrow=50, ncol=5, byrow=TRUE)
dum4 <- matrix(c(0,0,0,1,0), nrow=50, ncol=5, byrow=TRUE)
dum5 <- matrix(c(0,0,0,0,1), nrow=50, ncol=5, byrow=TRUE)
time2 <- as_covariate_rsiena(dum2, type="monadic")
time3 <- as_covariate_rsiena(dum3, type="monadic")
time4 <- as_covariate_rsiena(dum4, type="monadic")
time5 <- as_covariate_rsiena(dum5, type="monadic")
mydata <- make_data_rsiena(mynet1, time2, time3, time4, time5)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, list(transTrip, outAct))
#>   effectNumber effectName           shortName include fix   test  initialValue
#> 1  28          transitive triplets  transTrip TRUE    FALSE FALSE          0  
#> 2 122          outdegree - activity outAct    TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
#> 2 0   
## corresponding to includeTimeDummy(myeff, density, timeDummy="all"):
myeff <- set_effect(myeff, egoX, covar1='time2')
#>   effectNumber effectName shortName include fix   test  initialValue parm
#> 1 284          time2 ego  egoX      TRUE    FALSE FALSE          0   0   
myeff <- set_effect(myeff, egoX, covar1='time3')
#>   effectNumber effectName shortName include fix   test  initialValue parm
#> 1 474          time3 ego  egoX      TRUE    FALSE FALSE          0   0   
myeff <- set_effect(myeff, egoX, covar1='time4')
#>   effectNumber effectName shortName include fix   test  initialValue parm
#> 1 664          time4 ego  egoX      TRUE    FALSE FALSE          0   0   
myeff <- set_effect(myeff, egoX, covar1='time5')
#>   effectNumber effectName shortName include fix   test  initialValue parm
#> 1 854          time5 ego  egoX      TRUE    FALSE FALSE          0   0   
## corresponding to myeff <- includeTimeDummy(myeff, recip, timeDummy="2,3,5"):
myeff <- set_interaction(myeff, list(egoX, recip), covar1=c('time2', ''))
#>   effectNumber effectName              shortName include fix   test 
#> 1   22         reciprocity             recip     TRUE    FALSE FALSE
#> 2  284         time2 ego               egoX      TRUE    FALSE FALSE
#> 3 1029         time2 ego x reciprocity unspInt   TRUE    FALSE FALSE
#>   initialValue parm effect1 effect2
#> 1          0   0      0      0     
#> 2          0   0      0      0     
#> 3          0   0    284     22     
myeff <- set_interaction(myeff, list(egoX, recip), covar1=c('time3', ''))
#>   effectNumber effectName              shortName include fix   test 
#> 1   22         reciprocity             recip     TRUE    FALSE FALSE
#> 2  474         time3 ego               egoX      TRUE    FALSE FALSE
#> 3 1032         time3 ego x reciprocity unspInt   TRUE    FALSE FALSE
#>   initialValue parm effect1 effect2
#> 1          0   0      0      0     
#> 2          0   0      0      0     
#> 3          0   0    474     22     
myeff <- set_interaction(myeff, list(egoX, recip), covar1=c('time5', ''))
#>   effectNumber effectName              shortName include fix   test 
#> 1   22         reciprocity             recip     TRUE    FALSE FALSE
#> 2  854         time5 ego               egoX      TRUE    FALSE FALSE
#> 3 1035         time5 ego x reciprocity unspInt   TRUE    FALSE FALSE
#>   initialValue parm effect1 effect2
#> 1          0   0      0      0     
#> 2          0   0      0      0     
#> 3          0   0    854     22     
## corresponding to myeff <- includeTimeDummy(myeff, outAct, timeDummy="4"):
myeff <- set_interaction(myeff, list(egoX, outAct), covar1=c('time4', ''))
#>   effectNumber effectName                       shortName include fix   test 
#> 1  122         outdegree - activity             outAct    TRUE    FALSE FALSE
#> 2  664         time4 ego                        egoX      TRUE    FALSE FALSE
#> 3 1038         time4 ego x outdegree - activity unspInt   TRUE    FALSE FALSE
#>   initialValue parm effect1 effect2
#> 1          0   0      0       0    
#> 2          0   0      0       0    
#> 3          0   0    664     122    
if (FALSE) { # \dontrun{
(anspp <- siena(mydata, effects=myeff, control_algo=myalgo, batch=TRUE))
## anspp contains identical results as ansp above.
} # }

## A demonstration of RateX heterogeneity.
if (FALSE) { # \dontrun{
mynet1 <- as_dependent_rsiena(array(c(s501, s502, s503), dim=c(50, 50, 3)))
myccov <- as_covariate_rsiena(s50a[,1], type="monadic")
mydata <- make_data_rsiena(mynet1, myccov)
myeff <- make_specification(mydata)
myeff <-  set_effect(myeff, list(transTrip, outAct))
myeff <- includeTimeDummy(myeff, RateX, type="rate", covar1="myccov")
(ans <- siena(mydata, effects=myeff, control_algo=myalgo, batch=TRUE))
} # }
```
