# Function to include time dummy effects in a Siena model

This function specifies time heterogeneity for selected effects in a
Siena model, by interacting them with time dummies, without explicitly
using time-dependent covariates.

## Usage

``` r
includeTimeDummy(myeff, ..., timeDummy="all", depvar=myeff$name[1], 
       type="eval", covar1="", covar2="", include=TRUE, character=FALSE)
```

## Arguments

- myeff:

  A Siena effects object as created by
  [`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md).

- ...:

  Short names to identify the effects for which interactions with time
  dummies should be included or excluded. This function cannot be used
  for regular interaction effects.

- timeDummy:

  Character string. Either "all" or the periods for which to create
  dummies (from 1 to (number of waves - 1)), space delimited.

- include:

  Boolean. default TRUE, but can be switched to FALSE to turn off an
  effect.

- depvar:

  Name of dependent network or behavioral variable for which effects are
  being included. Defaults to the first in the effects object.

- type:

  Type of dummy effects to be interacted.

- covar1:

  Name of variable where needed to completely identify the effects e.g.
  covariate name or behavior variable name.

- covar2:

  Name of variable where needed to completely identify the effects e.g.
  covariate name or behavior variable name.

- character:

  Boolean: are the effect names character strings or not

## Details

The arguments (..., `name, covar1, covar2`) should identify the effects
completely.  
See
[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md)
and
[`effectsDocumentation`](https://stocnet.github.io/rsiena/reference/effectsDocumentation.md)
for more information about this.

This function operates by setting the `timeDummy` column on selected
rows of a Siena effects object, thereby specifying interactions of the
specified effect or effects with dummy variables for the specified
periods. The `timeDummy` column of `myeff` will be set to include the
values requested if `include=TRUE`, and to exclude them for
`include=FALSE`.

For an effects object in which the `timeDummy` column of some of the
included effects includes some or all period numbers, interactions of
those effects with ego effects of time dummies for the indicated periods
will also be estimated by
[`siena`](https://stocnet.github.io/rsiena/reference/siena.md). For the
outdegree effect this is just the ego effect of the time dummies. If ...
does not include the outdegree effect, then still this ego effect will
be created, but its parameter will be fixed to 0.

An alternative to the use of `includeTimeDummy` is to define
time-dependent actor covariates (dummy variables or other functions of
wave number that are the same for all actors), include these in the data
set through
[`make_data_rsiena`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md),
and include interactions of other effects with ego effects of these
time-dependent actor covariates by
[`set_interaction`](https://stocnet.github.io/rsiena/reference/set_interaction.md).
This is illustrated in an example in the help file for
[`test_time`](https://stocnet.github.io/rsiena/reference/test_time.md).
Using `includeTimeDummy` is easier; on the other hand, using
self-defined interactions with time-dependent variables gives more
control (e.g., it will allow to specify linear time dependence and test
time heterogeneity for interaction effects).

## Value

An updated version of `myeff`, with the `timeDummy` column for one or
more rows updated. Details of the rows altered will be printed.

## References

See <https://www.stats.ox.ac.uk/~snijders/siena/> for general
information on RSiena.

## Author

Josh Lospinoso

## See also

[`sienaTimeTest`](https://stocnet.github.io/rsiena/reference/test_time.md),
[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md),
[`includeEffects`](https://stocnet.github.io/rsiena/reference/includeEffects.md),
[`effectsDocumentation`](https://stocnet.github.io/rsiena/reference/effectsDocumentation.md).

## Examples

``` r
if (FALSE) { # \dontrun{
## Estimate a restricted model
mynet <- as_dependent_rsiena(array(c(s501, s502, s503), dim=c(50, 50, 3)))
mydata <- make_data_rsiena(mynet)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, list(outAct, transTrip))
(ans <- siena(mydata, effects=myeff))

## Conduct the score type test to assess whether heterogeneity is present.
tt <- sienaTimeTest(ans)
summary(tt)

## Suppose that we wish to include a time dummy.
## Since there are three waves, the number of periods is two.
## This means that only one time dummy can be included for
## the interactions. The default is for period 2;
## an equivalent model, but with different parameters
## (that can be transformed into each other) is obtained
## when the dummies are defined for period 1.
myeff <- includeTimeDummy(myeff, density, recip, timeDummy="2")
myeff       # Note the \code{timeDummy} column.
(ans2 <- siena(mydata, effects=myeff))

## Re-assess the time heterogeneity
tt2 <- sienaTimeTest(ans2)
summary(tt2)

## And so on..
} # }
```
