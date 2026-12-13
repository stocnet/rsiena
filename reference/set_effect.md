# Function to change the specification of a Siena model.

This function provides an interface to change the specification of a
Siena model by setting various columns in an effects object.  
The function `set_effect` combines the functionality of `setEffect` and
[`includeEffects`](https://stocnet.github.io/rsiena/reference/includeEffects.md).
`set_effect` now is preferred. The oher two are kept for backward
compatibility.  

## Usage

``` r
# S3 method for class 'sienaEffects'
set_effect(x, shortNames, type="eval",
            depvar=x$name[1], covar1="", covar2="",
            effect1=0, effect2=0, effect3=0, period=1, group=1, 
            parameter=NULL, initialValue = 0, random=FALSE,
            timeDummy = ",", 
            include=TRUE, fix=FALSE, test=FALSE, verbose=TRUE, ...)

setEffect(x, shortName, parameter = NULL,
    fix = FALSE, test = FALSE, random=FALSE, initialValue = 0,
    timeDummy = ",", include = TRUE,
    name = x$name[1], type = "eval", interaction1 = "",
    interaction2 = "", effect1=0, effect2=0, effect3=0,
    period=1, group=1, character=FALSE, verbose = TRUE)
```

## Arguments

- x:

  a Siena effects object as created by
  [`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md)

- shortNames:

  A shortName or list of shortNames (all with or all without quotes) to
  identify the effect which should be changed.

- shortName:

  A shortName to identify the effect which should be changed.

- depvar:

  Name of dependent variable (network or behavior) for which
  interactions are being defined. Defaults to the first in the effects
  object.

- covar1:

  Name of siena object where needed to completely identify the effect
  e.g. covariate name or behavior variable name.

- covar2:

  Name of siena object where needed to completely identify the effect
  e.g. covariate name or behavior variable name.

- parameter:

  Value of internal effect parameter. If `NULL`, no change is made.

- fix:

  For fixing effects. Boolean required. Default `FALSE`.

- test:

  For testing effects by score-type tests. Boolean required. Default
  `FALSE`.

- random:

  For specifying that effects will vary randomly; used only in function
  `sienaBayes` in package `multiSiena`. Not relevant for `RSiena` at
  this moment. Boolean required. Default `FALSE`.

- initialValue:

  Initial value for estimation. Default 0.

- timeDummy:

  string: Comma delimited string of which periods to dummy.
  Alternatively, use
  [`includeTimeDummy`](https://stocnet.github.io/rsiena/reference/includeTimeDummy.md).

- include:

  Boolean. default `TRUE`, but can be switched to `FALSE` to turn off an
  effect.

- name:

  Name of dependent variable (network or behavior) for which the effect
  is being modified. Defaults to the first in the effects object, which
  is the first dependent variable specified in
  [`make_data_rsiena`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md).

- type:

  Character string indicating the type of the effect to be changed :
  "rate", "eval", "endow", or "creation". Default "eval".

- interaction1:

  Name of siena object where needed to completely identify the effect
  e.g. covariate name or behavior variable name.

- interaction2:

  Name of siena object where needed to completely identify the effect
  e.g. covariate name or behavior variable name.

- effect1:

  Only for `shortName=unspInt, behUnspInt` or `contUnspInt`, which means
  this is a user-defined interaction effect: `effect1` is the row number
  in `x` of the first component of the interaction effect.

- effect2:

  See `effect1`: second component of interaction effect.

- effect3:

  See `effect1`: third component of interaction effect.

- period:

  Number of period if basic rate. Use numbering within groups.

- group:

  Number of group if basic rate. Only relevant for
  [`sienaGroup`](https://stocnet.github.io/rsiena/reference/make_group_rsiena.md)
  data sets.

- character:

  Boolean: whether the short name is a character string.

- verbose:

  Boolean: should the print of altered effects be produced.

- ...:

  Additional arguments, not used now.

## Details

Recall from the help page for
[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md)
that a Siena effects object (class  
`sienaEffects` or `sienaGroupEffects`) is a
[`data.frame`](https://rdrr.io/r/base/data.frame.html); the rows in the
data frame are the effects for this data set; some of the
columns/variables of the data frame are used to identify the effect,
other columns/variables define how this effect is used in the
estimation.  
The function `set_effect` can operate on several effects simultaneously,
but in a less detailed way. Using `set_effect` for only one effect can
change not only the value of the column `include`, but also those of
`initialValue` and `parm`. The arguments `shortName`, `name`, `type`,
`interaction1`, `interaction2`, `effect1`, `effect2`, `effect3`,
`period`, and `group` should identify one effect completely.  
(Not all of them are needed; see
[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md).)  
The call of `setEffect` will set, for this effect, the column elements
of the resulting effects object for `parm`, `fix`, `test`,
`randomEffects`, `initialValue`, `timeDummy`, and `include` to the
values requested.  
For `setEffect` the `shortName` must not be set between quotes, unless
`character=TRUE`.

The input names `interaction1` and `interaction2` for `setEffect` do not
themselves refer to created interactions, but to dependence of the base
effects on other variables in the data set. They are used to completely
identify the effects.

A value for `parameter` should be given only if only one effect is
specified in `shortNames`. If it is given, the occurrences of `#` in the
original effect and function names are replaced by this value. If a
value for `parameter` is not given, the current value of the internal
effect parameter of this effect is used.

If more than one `shortNames` are given in `set_effect`, they should be
in a list, and keywords `parameter`, `effect1`, `effect2`, `effect3`,
`period`, and `group` are disregarded.

## Value

An object of class
[`sienaEffects`](https://stocnet.github.io/rsiena/reference/make_specification.md)
or
[`sienaGroupEffects`](https://stocnet.github.io/rsiena/reference/make_specification.md).
This will be an updated version of the input effects object, with one
row updated. Details of the rows altered will be printed, unless
`verbose=FALSE`.

## References

See <https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Ruth Ripley, Tom Snijders

## See also

[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md),
[`set_interaction`](https://stocnet.github.io/rsiena/reference/set_interaction.md),
[`includeGMoMStatistics`](https://stocnet.github.io/rsiena/reference/includeGMoMStatistics.md),  
[`update_specification`](https://stocnet.github.io/rsiena/reference/updateTheta.md),
[`print.sienaEffects`](https://stocnet.github.io/rsiena/reference/print.sienaEffects.md),
[`effectsDocumentation`](https://stocnet.github.io/rsiena/reference/effectsDocumentation.md).

## Examples

``` r
mynet <- as_dependent_rsiena(array(c(s501, s502, s503), dim=c(50, 50, 3)))
mybeh <- as_dependent_rsiena(s50a, type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, gwespFF)
#>   effectNumber effectName             shortName include fix   test 
#> 1 55           GWESP I -> K -> J (69) gwespFF   TRUE    FALSE FALSE
#>   initialValue parm
#> 1          0   69  
myeff <- set_effect(myeff, list(inPop, outAct))
#>   effectNumber effectName            shortName include fix   test  initialValue
#> 1  79          indegree - popularity inPop     TRUE    FALSE FALSE          0  
#> 2 116          outdegree - activity  outAct    TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
#> 2 0   
myeff <- set_effect(myeff, "gwespFB")
#>   effectNumber effectName             shortName include fix   test 
#> 1 61           GWESP I -> K <- J (69) gwespFB   TRUE    FALSE FALSE
#>   initialValue parm
#> 1          0   69  
myeff <- set_effect(myeff, simX, covar1="mybeh")
#>   effectNumber effectName       shortName include fix   test  initialValue parm
#> 1 324          mybeh similarity simX      TRUE    FALSE FALSE          0   0   
myeff
#>    name  effectName                     include fix   test  initialValue parm
#> 1  mynet constant mynet rate (period 1) TRUE    FALSE FALSE    4.69604    0  
#> 2  mynet constant mynet rate (period 2) TRUE    FALSE FALSE    4.32885    0  
#> 3  mynet outdegree (density)            TRUE    FALSE FALSE   -1.46770    0  
#> 4  mynet reciprocity                    TRUE    FALSE FALSE    0.00000    0  
#> 5  mynet GWESP I -> K -> J (69)         TRUE    FALSE FALSE    0.00000   69  
#> 6  mynet GWESP I -> K <- J (69)         TRUE    FALSE FALSE    0.00000   69  
#> 7  mynet indegree - popularity          TRUE    FALSE FALSE    0.00000    0  
#> 8  mynet outdegree - activity           TRUE    FALSE FALSE    0.00000    0  
#> 9  mynet mybeh similarity               TRUE    FALSE FALSE    0.00000    0  
#> 10 mybeh rate mybeh (period 1)          TRUE    FALSE FALSE    0.70571    0  
#> 11 mybeh rate mybeh (period 2)          TRUE    FALSE FALSE    0.84939    0  
#> 12 mybeh mybeh linear shape             TRUE    FALSE FALSE    0.32237    0  
#> 13 mybeh mybeh quadratic shape          TRUE    FALSE FALSE    0.00000    0  
# Specify an effect parameter:
myeff <- set_effect(myeff, outTrunc, parameter=1)
#>   effectNumber effectName         shortName include fix   test  initialValue
#> 1 132          outdegree-trunc(1) outTrunc  TRUE    FALSE FALSE          0  
#>   parm
#> 1 1   
myeff
#>    name  effectName                     include fix   test  initialValue parm
#> 1  mynet constant mynet rate (period 1) TRUE    FALSE FALSE    4.69604    0  
#> 2  mynet constant mynet rate (period 2) TRUE    FALSE FALSE    4.32885    0  
#> 3  mynet outdegree (density)            TRUE    FALSE FALSE   -1.46770    0  
#> 4  mynet reciprocity                    TRUE    FALSE FALSE    0.00000    0  
#> 5  mynet GWESP I -> K -> J (69)         TRUE    FALSE FALSE    0.00000   69  
#> 6  mynet GWESP I -> K <- J (69)         TRUE    FALSE FALSE    0.00000   69  
#> 7  mynet indegree - popularity          TRUE    FALSE FALSE    0.00000    0  
#> 8  mynet outdegree - activity           TRUE    FALSE FALSE    0.00000    0  
#> 9  mynet outdegree-trunc(1)             TRUE    FALSE FALSE    0.00000    1  
#> 10 mynet mybeh similarity               TRUE    FALSE FALSE    0.00000    0  
#> 11 mybeh rate mybeh (period 1)          TRUE    FALSE FALSE    0.70571    0  
#> 12 mybeh rate mybeh (period 2)          TRUE    FALSE FALSE    0.84939    0  
#> 13 mybeh mybeh linear shape             TRUE    FALSE FALSE    0.32237    0  
#> 14 mybeh mybeh quadratic shape          TRUE    FALSE FALSE    0.00000    0  
# Set the initial rate parameter for one period:
myeff <- set_effect(myeff, Rate, initialValue=1.5, depvar="mybeh",
                   type="rate", period=2)
#>   effectNumber effectName            shortName include fix   test  initialValue
#> 1 487          rate mybeh (period 2) Rate      TRUE    FALSE FALSE        1.5  
#>   parm
#> 1 0   
myeff
#>    name  effectName                     include fix   test  initialValue parm
#> 1  mynet constant mynet rate (period 1) TRUE    FALSE FALSE    4.69604    0  
#> 2  mynet constant mynet rate (period 2) TRUE    FALSE FALSE    4.32885    0  
#> 3  mynet outdegree (density)            TRUE    FALSE FALSE   -1.46770    0  
#> 4  mynet reciprocity                    TRUE    FALSE FALSE    0.00000    0  
#> 5  mynet GWESP I -> K -> J (69)         TRUE    FALSE FALSE    0.00000   69  
#> 6  mynet GWESP I -> K <- J (69)         TRUE    FALSE FALSE    0.00000   69  
#> 7  mynet indegree - popularity          TRUE    FALSE FALSE    0.00000    0  
#> 8  mynet outdegree - activity           TRUE    FALSE FALSE    0.00000    0  
#> 9  mynet outdegree-trunc(1)             TRUE    FALSE FALSE    0.00000    1  
#> 10 mynet mybeh similarity               TRUE    FALSE FALSE    0.00000    0  
#> 11 mybeh rate mybeh (period 1)          TRUE    FALSE FALSE    0.70571    0  
#> 12 mybeh rate mybeh (period 2)          TRUE    FALSE FALSE    1.50000    0  
#> 13 mybeh mybeh linear shape             TRUE    FALSE FALSE    0.32237    0  
#> 14 mybeh mybeh quadratic shape          TRUE    FALSE FALSE    0.00000    0  
```
