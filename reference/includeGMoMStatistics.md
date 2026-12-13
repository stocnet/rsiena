# Function to include GMoM statistics in a Siena model

This function can be used for including one or more GMoM statistics by
modifying a Siena effects object.

## Usage

``` r
includeGMoMStatistics(myeff, ..., include=TRUE, 
                        depvar=myeff$name[1], covar1="", covar2="",
                        character=FALSE, verbose=TRUE)
```

## Arguments

- myeff:

  a Siena effects object as created by
  [`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md).

- ...:

  short names to identify the GMoM statistics which should be included
  or excluded.

- include:

  Boolean; default TRUE, but can be switched to FALSE to turn off an
  effect.

- depvar:

  Name of dependent variable (network or behavior) for which statistics
  are being included. Defaults to the first in the effects object.

- covar1:

  Name of siena object where needed to completely identify the effects
  e.g. covariate name or behavior variable name.

- covar2:

  Name of siena object where needed to completely identify the effects
  e.g. covariate name or behavior variable name.

- character:

  Boolean: are the statistic names character strings or not.

- verbose:

  Boolean: should the print of altered statistic be produced.

## Details

The names `covar1` and `covar2` refer to the dependence of the GMoM
statistics on other variables in the data set. The arguments should
identify the GMoM statistic completely. The type does not have to be
specified, as it is `gmm` for all GMoM statistiscs in the effects
object.  
The short names must not be set between quotes, unless you use
`character=TRUE`.

The function `includeGMoMStatistics` operates as an interface setting
the "include" column on selected rows of the effects object, to the
value requested (`TRUE` or `FALSE`).

## Value

An updated version of the input effects object, with the `include`
column for one or more rows updated. Details of the rows altered will be
printed.

## References

See <https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Viviana Amati.

## See also

[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md),
[`set_effect`](https://stocnet.github.io/rsiena/reference/set_effect.md),
[`set_interaction`](https://stocnet.github.io/rsiena/reference/set_interaction.md),
[`print.sienaEffects`](https://stocnet.github.io/rsiena/reference/print.sienaEffects.md)

## Examples

``` r
  mynet1 <- as_dependent_rsiena(array(c(s501, s502, s503), dim=c(50, 50, 3)))
  mybeh  <- as_dependent_rsiena(s50a, type="behavior")
  mydata <- make_data_rsiena(mynet1, mybeh)
  myeff <- make_specification(mydata)
  myeff <- includeGMoMStatistics(myeff, egoX_gmm, covar1="mybeh")
#>     name shortName type include
#> 1 mynet1  egoX_gmm  gmm    TRUE
  myeff
#> 
#>  Effects and statistics for estimation by the Generalized Method of Moments
#> 
#>  Effects
#>   name   effectName                      include fix   test  initialValue parm
#> 1 mynet1 constant mynet1 rate (period 1) TRUE    FALSE FALSE    4.69604   0   
#> 2 mynet1 constant mynet1 rate (period 2) TRUE    FALSE FALSE    4.32885   0   
#> 3 mynet1 outdegree (density)             TRUE    FALSE FALSE   -1.46770   0   
#> 4 mynet1 reciprocity                     TRUE    FALSE FALSE    0.00000   0   
#> 5 mybeh  rate mybeh (period 1)           TRUE    FALSE FALSE    0.70571   0   
#> 6 mybeh  rate mybeh (period 2)           TRUE    FALSE FALSE    0.84939   0   
#> 7 mybeh  mybeh linear shape              TRUE    FALSE FALSE    0.32237   0   
#> 8 mybeh  mybeh quadratic shape           TRUE    FALSE FALSE    0.00000   0   
#>   type
#> 1 rate
#> 2 rate
#> 3 eval
#> 4 eval
#> 5 rate
#> 6 rate
#> 7 eval
#> 8 eval
#> 
#>  Regular and GMoM statistics
#>   name   effectName                      Statistic
#> 1 mynet1 constant mynet1 rate (period 1) Regular  
#> 2 mynet1 constant mynet1 rate (period 2) Regular  
#> 3 mynet1 outdegree (density)             Regular  
#> 4 mynet1 reciprocity                     Regular  
#> 5 mybeh  rate mybeh (period 1)           Regular  
#> 6 mybeh  rate mybeh (period 2)           Regular  
#> 7 mybeh  mybeh linear shape              Regular  
#> 8 mybeh  mybeh quadratic shape           Regular  
#> 9 mynet1 mybeh ego                       GMoM     
```
