# Function to include effects in a Siena model

This function can be used for model specification by modifying a Siena
effects object.  
This function now is superseded by
[`set_effect`](https://stocnet.github.io/rsiena/reference/set_effect.md).

## Usage

``` r
includeEffects(myeff, ..., include = TRUE, name = myeff$name[1], 
 type = "eval", interaction1 = "", interaction2 = "", 
 fix=FALSE, test=FALSE, character=FALSE, verbose = TRUE)
```

## Arguments

- myeff:

  a Siena effects object as created by
  [`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md)

- ...:

  short names to identify the effects which should be included or
  excluded.

- include:

  Boolean. default TRUE, but can be switched to FALSE to turn off an
  effect.

- name:

  Name of dependent variable (network or behavior) for which effects are
  being included. Defaults to the first in the effects object, which is
  the first dependent variable specified in
  [`sienaDataCreate`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md).

- type:

  Type of effects to be included: "eval", "endow", "creation", or
  "rate".

- interaction1:

  Name of siena object where needed to completely identify the effects,
  e.g., covariate name or behavior variable name.

- interaction2:

  Name of siena object where needed to completely identify the effects,
  e.g., covariate name or behavior variable name.

- fix:

  Boolean. Are the effects to be fixed at the value stored in
  `myeff$initialValue` or not.

- test:

  Boolean. Are the effects to be tested or not (requires `fix`).

- character:

  Boolean: are the effect names character strings or not.

- verbose:

  Boolean: should the print of altered effects be produced.

## Details

Recall from the help page for
[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md)
that a Siena effects object (class `sienaEffects` or
`sienaGroupEffects`) is a
[`data.frame`](https://rdrr.io/r/base/data.frame.html); the rows in the
data frame are the effects for this data set; some of the
columns/variables of the data frame are used to identify the effect,
other columns/variables define how this effect is used in the
estimation.  

The function `includeEffects` operates as an interface setting the
"include" column on selected rows of the effects object, to the value
requested (`TRUE` or `FALSE`). The selected effects must be indicated by
the arguments ..., `type`, and (if necessary) `interaction1` and
`interaction2`. The names `interaction1` and `interaction2` do not refer
to interactions between effects, but to dependence of effects on other
variables in the data set. The arguments should identify the effects
completely.  
The short names must not be set between quotes, unless you use
`character=TRUE`.

Note that the internal effect parameter has a default value which
differs between effects. This can be set by function
[`setEffect`](https://stocnet.github.io/rsiena/reference/set_effect.md).
Also the value of `myeff$initialValue` can be set by this function. The
function
[`setEffect`](https://stocnet.github.io/rsiena/reference/set_effect.md)
operates on the effects object in a more detailed way, but applies to
one effect at the time.

Further information about Siena effects objects is given in the help
page for
[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md).

A list of all effects available in a given effects object (e.g.,
`myeff`), including their names of dependent variables, effect names,
short names, and values of `interaction1` and `interaction2` (if any),
is obtained by executing
[`effectsDocumentation`](https://stocnet.github.io/rsiena/reference/effectsDocumentation.md)`(myeff)`.

The input names `interaction1` and `interaction2` do not themselves
refer to created interactions, but to dependence of the base effects on
other variables in the data set. They are used to completely identify
the effects.

## Value

An updated version of the input effects object, with the `include`,
`test`, and `fix` columns for one or more rows updated. Details of the
rows altered will be printed.

## References

See <https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Ruth Ripley

## See also

[`set_effect`](https://stocnet.github.io/rsiena/reference/set_effect.md),
[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md),
[`set_interaction`](https://stocnet.github.io/rsiena/reference/set_interaction.md),
[`includeGMoMStatistics`](https://stocnet.github.io/rsiena/reference/includeGMoMStatistics.md),
[`update_specification`](https://stocnet.github.io/rsiena/reference/updateTheta.md),
[`print.sienaEffects`](https://stocnet.github.io/rsiena/reference/print.sienaEffects.md),
[`effectsDocumentation`](https://stocnet.github.io/rsiena/reference/effectsDocumentation.md)

## Examples

``` r
   
mynet <- as_dependent_rsiena(array(c(s501, s502, s503), dim=c(50, 50, 3)))
mybeh  <- as_dependent_rsiena(s50a, type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, avAlt, depvar="mybeh", covar1="mynet")
#>   effectNumber effectName          shortName include fix   test  initialValue
#> 1 590          mybeh average alter avAlt     TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
myeff <- set_effect(myeff, list(transTrip, outAct))
#>   effectNumber effectName           shortName include fix   test  initialValue
#> 1  22          transitive triplets  transTrip TRUE    FALSE FALSE          0  
#> 2 116          outdegree - activity outAct    TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
#> 2 0   
myeff
#>    name  effectName                     include fix   test  initialValue parm
#> 1  mynet constant mynet rate (period 1) TRUE    FALSE FALSE    4.69604   0   
#> 2  mynet constant mynet rate (period 2) TRUE    FALSE FALSE    4.32885   0   
#> 3  mynet outdegree (density)            TRUE    FALSE FALSE   -1.46770   0   
#> 4  mynet reciprocity                    TRUE    FALSE FALSE    0.00000   0   
#> 5  mynet transitive triplets            TRUE    FALSE FALSE    0.00000   0   
#> 6  mynet outdegree - activity           TRUE    FALSE FALSE    0.00000   0   
#> 7  mybeh rate mybeh (period 1)          TRUE    FALSE FALSE    0.70571   0   
#> 8  mybeh rate mybeh (period 2)          TRUE    FALSE FALSE    0.84939   0   
#> 9  mybeh mybeh linear shape             TRUE    FALSE FALSE    0.32237   0   
#> 10 mybeh mybeh quadratic shape          TRUE    FALSE FALSE    0.00000   0   
#> 11 mybeh mybeh average alter            TRUE    FALSE FALSE    0.00000   0   
```
