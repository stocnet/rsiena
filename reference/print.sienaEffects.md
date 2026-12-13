# Print methods for Siena effects objects

Prints the major columns of the effects object. Or all, with any
non-atomic columns listed separately.

## Usage

``` r
# S3 method for class 'sienaEffects'
print(x, fileName = NULL, includeOnly=TRUE,
   expandDummies = FALSE, includeRandoms = FALSE, dropRates=FALSE,
   includeShortNames=FALSE, ...)
# S3 method for class 'sienaEffects'
summary(object, fileName = NULL,
   includeOnly=TRUE, expandDummies = FALSE, ...)
# S3 method for class 'summary.sienaEffects'
print(x, fileName = NULL, ...)
```

## Arguments

- object:

  An object of class `sienaEffects`.

- x:

  An object of class `sienaEffects` or `summary.sienaEffects` as
  appropriate.

- fileName:

  Character string denoting file name if file output desired.

- includeOnly:

  Boolean. If `TRUE`, only effects with the include flag `TRUE` will be
  printed.

- expandDummies:

  Interpret the `timeDummy` column and show any effects which would be
  added by `sienaTimeFix`.

- includeRandoms:

  Boolean. If `TRUE`, also the `randomEffects` column will be printed.

- includeShortNames:

  Boolean. If `TRUE`, also the `shortName` column will be printed.

- dropRates:

  Boolean. If `TRUE`, do not print the rows for basic rate effects.

- ...:

  For extra arguments (none used at present).

## Value

The function `print.sienaEffects` prints details of the main columns of
the selected rows of the effects object.  
If the effects object includes statistics for the Generalized Method of
Moments (GMoM), as included by function
[`includeGMoMStatistics`](https://stocnet.github.io/rsiena/reference/includeGMoMStatistics.md)
and for which `type=gmm`, the print consists of two parts: the first
consists of the included effects for the probability model, the second
of the statistics used for GMoM estimation.

The function `summary.sienaEffects` checks the rows for valid printing
via  
`print.data.frame` and excludes any that will fail. The OK columns are
printed first, followed by any others.

Output from either can be directed to a file by using the argument
`filename`.

## References

See <https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Ruth Ripley, modifications by Tom Snijders and Viviana Amati.

## See also

[`sienaEffects`](https://stocnet.github.io/rsiena/reference/make_specification.md),
[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md),
[`set_effect`](https://stocnet.github.io/rsiena/reference/set_effect.md),
[`includeGMoMStatistics`](https://stocnet.github.io/rsiena/reference/includeGMoMStatistics.md),  
[`test_time`](https://stocnet.github.io/rsiena/reference/test_time.md),
[`effectsDocumentation`](https://stocnet.github.io/rsiena/reference/effectsDocumentation.md)

## Examples

``` r
mynet <- as_dependent_rsiena(
           array(c(s501, s502, s503), dim=c(50, 50, 3)))
mybeh <- as_dependent_rsiena(s50a, type="behavior")
mycovar <- as_covariate_rsiena(rnorm(50))
mydyadcovar <- as_covariate_rsiena(
              matrix(as.numeric(rnorm(2500) > 2), nrow=50),
              type="oneMode")
(mydata <- make_data_rsiena(mynet, mybeh, mycovar, mydyadcovar))
#> Dependent variables:  mynet, mybeh 
#> Number of observations: 3 
#> 
#> Nodeset                  Actors 
#> Number of nodes              50 
#> 
#> Dependent variable mynet           
#> Type               oneMode         
#> Observations       3               
#> Nodeset            Actors          
#> Densities          0.046 0.047 0.05
#> 
#> Dependent variable mybeh   
#> Type               behavior
#> Observations       3       
#> Nodeset            Actors  
#> Range              1 - 5   
#> 
#> Constant covariates for node set < Actors > : 
#>    mycovar
#> 
#> Constant dyadic covariates for node sets < Actors, Actors > : 
#>    mydyadcovar
#> 
myeff <- make_specification(mydata)
print(myeff)
#>   name  effectName                     include fix   test  initialValue parm
#> 1 mynet constant mynet rate (period 1) TRUE    FALSE FALSE    4.69604   0   
#> 2 mynet constant mynet rate (period 2) TRUE    FALSE FALSE    4.32885   0   
#> 3 mynet outdegree (density)            TRUE    FALSE FALSE   -1.46770   0   
#> 4 mynet reciprocity                    TRUE    FALSE FALSE    0.00000   0   
#> 5 mybeh rate mybeh (period 1)          TRUE    FALSE FALSE    0.70571   0   
#> 6 mybeh rate mybeh (period 2)          TRUE    FALSE FALSE    0.84939   0   
#> 7 mybeh mybeh linear shape             TRUE    FALSE FALSE    0.32237   0   
#> 8 mybeh mybeh quadratic shape          TRUE    FALSE FALSE    0.00000   0   
print(myeff, includeShortNames=TRUE)
#>   effectNumber name  effectName                     shortName include fix  
#> 1   1          mynet constant mynet rate (period 1) Rate      TRUE    FALSE
#> 2   2          mynet constant mynet rate (period 2) Rate      TRUE    FALSE
#> 3  14          mynet outdegree (density)            density   TRUE    FALSE
#> 4  17          mynet reciprocity                    recip     TRUE    FALSE
#> 5 707          mybeh rate mybeh (period 1)          Rate      TRUE    FALSE
#> 6 708          mybeh rate mybeh (period 2)          Rate      TRUE    FALSE
#> 7 725          mybeh mybeh linear shape             linear    TRUE    FALSE
#> 8 728          mybeh mybeh quadratic shape          quad      TRUE    FALSE
#>   test  initialValue parm
#> 1 FALSE    4.69604   0   
#> 2 FALSE    4.32885   0   
#> 3 FALSE   -1.46770   0   
#> 4 FALSE    0.00000   0   
#> 5 FALSE    0.70571   0   
#> 6 FALSE    0.84939   0   
#> 7 FALSE    0.32237   0   
#> 8 FALSE    0.00000   0   
summary(myeff)
#>                   name                     effectName
#> mynet.rate.1     mynet constant mynet rate (period 1)
#> mynet.rate.2     mynet constant mynet rate (period 2)
#> mynet.obj.eval.1 mynet            outdegree (density)
#> mynet.obj.eval.2 mynet                    reciprocity
#> mybeh.rate.1     mybeh          rate mybeh (period 1)
#> mybeh.rate.2     mybeh          rate mybeh (period 2)
#> mybeh.obj.eval.1 mybeh             mybeh linear shape
#> mybeh.obj.eval.2 mybeh          mybeh quadratic shape
#>                                                      functionName shortName
#> mynet.rate.1                 Amount of network change in period 1      Rate
#> mynet.rate.2                 Amount of network change in period 2      Rate
#> mynet.obj.eval.1                                   Number of ties   density
#> mynet.obj.eval.2                      Number of reciprocated ties     recip
#> mybeh.rate.1     Amount of behavioral change in period 1 on mybeh      Rate
#> mybeh.rate.2     Amount of behavioral change in period 2 on mybeh      Rate
#> mybeh.obj.eval.1                               mybeh centered sum    linear
#> mybeh.obj.eval.2                       mybeh sum of cent. squares      quad
#>                  interaction1 interaction2 type basicRate include randomEffects
#> mynet.rate.1                               rate      TRUE    TRUE         FALSE
#> mynet.rate.2                               rate      TRUE    TRUE         FALSE
#> mynet.obj.eval.1                           eval     FALSE    TRUE          TRUE
#> mynet.obj.eval.2                           eval     FALSE    TRUE         FALSE
#> mybeh.rate.1                               rate      TRUE    TRUE         FALSE
#> mybeh.rate.2                               rate      TRUE    TRUE         FALSE
#> mybeh.obj.eval.1                           eval     FALSE    TRUE         FALSE
#> mybeh.obj.eval.2                           eval     FALSE    TRUE         FALSE
#>                    fix  test timeDummy initialValue parm functionType period
#> mynet.rate.1     FALSE FALSE         ,    4.6960424    0         rate      1
#> mynet.rate.2     FALSE FALSE         ,    4.3288454    0         rate      2
#> mynet.obj.eval.1 FALSE FALSE         ,   -1.4677046    0    objective   <NA>
#> mynet.obj.eval.2 FALSE FALSE         ,    0.0000000    0    objective   <NA>
#> mybeh.rate.1     FALSE FALSE         ,    0.7057143    0         rate      1
#> mybeh.rate.2     FALSE FALSE         ,    0.8493878    0         rate      2
#> mybeh.obj.eval.1 FALSE FALSE         ,    0.3223690    0    objective   <NA>
#> mybeh.obj.eval.2 FALSE FALSE         ,    0.0000000    0    objective   <NA>
#>                  rateType untrimmedValue effect1 effect2 effect3
#> mynet.rate.1         <NA>       0.000000       0       0       0
#> mynet.rate.2         <NA>       0.000000       0       0       0
#> mynet.obj.eval.1     <NA>      -1.467705       0       0       0
#> mynet.obj.eval.2     <NA>       0.000000       0       0       0
#> mybeh.rate.1         <NA>       0.000000       0       0       0
#> mybeh.rate.2         <NA>       0.000000       0       0       0
#> mybeh.obj.eval.1     <NA>       0.322369       0       0       0
#> mybeh.obj.eval.2     <NA>       0.000000       0       0       0
#>                  interactionType local setting effectFn statisticFn  netType
#> mynet.rate.1                      TRUE             NULL        NULL  oneMode
#> mynet.rate.2                      TRUE             NULL        NULL  oneMode
#> mynet.obj.eval.1          dyadic  TRUE             NULL        NULL  oneMode
#> mynet.obj.eval.2          dyadic  TRUE             NULL        NULL  oneMode
#> mybeh.rate.1                     FALSE             NULL        NULL behavior
#> mybeh.rate.2                     FALSE             NULL        NULL behavior
#> mybeh.obj.eval.1              OK  TRUE             NULL        NULL behavior
#> mybeh.obj.eval.2                  TRUE             NULL        NULL behavior
#>                  groupName group effectNumber
#> mynet.rate.1        Group1     1            1
#> mynet.rate.2        Group1     1            2
#> mynet.obj.eval.1    Group1     1           14
#> mynet.obj.eval.2    Group1     1           17
#> mybeh.rate.1        Group1     1          707
#> mybeh.rate.2        Group1     1          708
#> mybeh.obj.eval.1    Group1     1          725
#> mybeh.obj.eval.2    Group1     1          728
```
