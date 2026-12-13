# Function to create user-specified interactions for a Siena model.

This function allows the user to include or exclude an interaction
effect in a Siena effects object.

## Usage

``` r
# S3 method for class 'sienaEffects'
set_interaction(x, shortNames, type="eval",
            depvar=x$name[1], covar1=rep("", 3), covar2=rep("", 3),
            initialValue = 0, random=FALSE,
            include=TRUE, fix=FALSE, test=FALSE, verbose=TRUE, ...)

includeInteraction(x, ..., include = TRUE, name = x$name[1],
    type = "eval", interaction1 = rep("", 3), interaction2 = rep("", 3),
    fix=FALSE, test=FALSE, random=FALSE,
    initialValue=0,
    character = FALSE, verbose = TRUE)
```

## Arguments

- x:

  A Siena effects object as created by
  [`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md),
  which is either an object of class `sienaEffects` or
  `sienaGroupEffects`.

- shortNames:

  List of 2 or 3 shortNames to identify the effects which should be
  interacted.

- type:

  Type of effects to be interacted.

- depvar:

  Name of dependent variable (network or behavior) for which
  interactions are being defined. Defaults to the first in the effects
  object.

- covar1:

  Vector of Siena objects where needed to completely identify the effect
  e.g. covariate name or behavior variable name. See the examples below.
  Trailing blanks may be omitted.

- covar2:

  Vector of Siena objects where needed to completely identify the effect
  e.g. covariate name or behavior variable name. Trailing blanks may be
  omitted.

- initialValue:

  Initial value for estimation. Default 0.

- random:

  For specifying that the interaction effect will vary randomly; not
  relevant for `RSiena` at this moment. Boolean required. Default FALSE.

- include:

  Boolean. default TRUE, but can be switched to FALSE to turn off an
  interaction.

- fix:

  Boolean. Are the effects to be fixed at the value stored in
  `x$initialValue` or not.

- test:

  Boolean. Are the effects to be tested or not (requires `fix`).

- character:

  Boolean: are the effect names character strings or not.

- verbose:

  Boolean: should the print of altered effects be produced.

- ...:

  for `includeInteraction`: 2 or 3 shortNames to identify the effects
  which should be interacted. Not used for `set_interaction`.

- name:

  Name of dependent variable (network or behavior) for which
  interactions are being defined. Defaults to the first in the effects
  object.

- interaction1:

  Vector of Siena objects where needed to completely identify the effect
  e.g. covariate name or behavior variable name. See the examples below.
  Trailing blanks may be omitted.

- interaction2:

  Vector of Siena objects where needed to completely identify the effect
  e.g. covariate name or behavior variable name. Trailing blanks may be
  omitted.

## Details

The details provided should uniquely identify two or three effects. If
so, an interaction effect will be created and included or not in the
model.  
Whether interactions between two or three given effects can be created
depends on their `interactionType` (which can be, for dependent network
variables, `empty`, `ego`, or `dyadic`; and for dependent behavioral
variables, `empty` `or OK`). Consult the section on Interaction Effects
in the manual for this. The `interactionType` is shown in the list of
effects obtained from the function  
[`effectsDocumentation`](https://stocnet.github.io/rsiena/reference/effectsDocumentation.md).  
The short names must not be set between quotes, unless you use
`character=TRUE`.  
From the point of view of model building it is usually advisable, when
including an interaction effect in a model, also to include the
corresponding main effects. This is however not enforced by
`set_interaction`.  

As from version 1.3.24, effects object have a "version" attribute.
Effects objects including interaction effects are not necessarily
compatible between versions of `RSiena`. Therefore it is recommended to
create such effects objects again when changing to a new version of
`RSiena`. If an effects object including any interaction effects is used
from an old version of `RSiena`, this will lead to a warning when
running
[`siena07`](https://stocnet.github.io/rsiena/reference/siena.md).  

An interaction effect does not have its own internal effect parameter.
The internal effect parameters of the interacting main effects are used,
whether or not these are included in the model. This implies that if an
interaction effect is included but not the corresponding main effects,
or not all of them, then nevertheless the internal effect parameters as
specified in the effects object are used for the interaction. These can
be set using function `setEffect` with the desired value of `parameter`
and (in this case) `include=FALSE` or `fix=TRUE, initialValue=0`.  
If an internal effect parameter is changed for one of the main effects
after the last call of  
`set_interaction` for a given interaction effect, this will not be
visible in the name of the interaction effect when the effects object is
printed. However, the correct value of the internal effect parameter
will be used by
[`siena07`](https://stocnet.github.io/rsiena/reference/siena.md).  
The values of the internal effect parameters can be checked for a
[`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
object `ans` produced by
[`siena07`](https://stocnet.github.io/rsiena/reference/siena.md) by
looking at `ans$effects`, which is the requested effects object to which
the main effects of the user-defined interactions were added, if they
were not included.  

Interaction effects are constructed from effects with shortName
`unspInt` (for networks),  
`behUnspInt` (for discrete behavior), and `contUnspInt` (for continuous
behavior) by specifying their elements `effect1` and `effect2`, and
possibly `effect3`. The shortName is not altered by this function.

The number of possible user-specified interaction effects is limited by
the parameters `nintn` (for dependent network variables) and `behNintn`
(for dependent behavior variables) in the call of
[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md),
which determine the numbers of effects with shortNames `unspInt`,
`behUnspInt`, and `contUnspInt` (for the latter two, the maximum is
`behNintn` each).

The input names `interaction1` and `interaction2`, which are vectors as
indicated above, do not themselves refer to created interactions, but to
dependence of the base effects on other variables in the data set. They
are used to completely identify the effects.  
The first element of these vectors applies to the first shortName, the
second to the second, and if ... contains 3 shortNames, the third to the
third. See the list of examples below for the interaction between
`recip` and `simX` for an example.

Further information about Siena effects objects is given in the help
page for  
[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md).

A list of all effects in a given effects object (e.g., `myeff`),
including their names of dependent variables, effect names, short names,
and values of interaction1 and interaction2 (if any), is obtained by
executing
[`effectsDocumentation`](https://stocnet.github.io/rsiena/reference/effectsDocumentation.md)`(myeff)`.

## Value

An updated version of the input effects object; if `include`, containing
the interaction effect between "effect1" and "effect2" and possibly
"effect3"; if not, without this interaction effect. The shortName of the
interaction effect is "unspInt" for network effects, "behUnspInt" for
discrete behavior effects, and "contUnspInt" for continuous behavior
effects.  
If `verbose=TRUE`, the interacting effects and the interaction effect
will be printed, with their row numbers in the effects object.

## References

See <https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Ruth Ripley, Tom Snijders

## See also

[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md),
[`set_effect`](https://stocnet.github.io/rsiena/reference/set_effect.md),
[`includeEffects`](https://stocnet.github.io/rsiena/reference/includeEffects.md),
[`effectsDocumentation`](https://stocnet.github.io/rsiena/reference/effectsDocumentation.md)` `

## Examples

``` r
mynet <- as_dependent_rsiena(array(c(s501, s502, s503), dim=c(50, 50, 3)))
alc <- as_covariate_rsiena(s50a)
sm <- as_covariate_rsiena(s50s)
mydata <- make_data_rsiena(mynet, alc, sm)
myeff <- make_specification(mydata)
myeff
#>   effectName                     include fix   test  initialValue parm
#> 1 constant mynet rate (period 1) TRUE    FALSE FALSE    4.69604   0   
#> 2 constant mynet rate (period 2) TRUE    FALSE FALSE    4.32885   0   
#> 3 outdegree (density)            TRUE    FALSE FALSE   -1.46770   0   
#> 4 reciprocity                    TRUE    FALSE FALSE    0.00000   0   
myeff <- set_effect(myeff, inPop)
#>   effectNumber effectName            shortName include fix   test  initialValue
#> 1 80           indegree - popularity inPop     TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
myeff <- set_interaction(myeff, list(recip, inPop))
#>   effectNumber effectName                          shortName include fix  
#> 1  17          reciprocity                         recip     TRUE    FALSE
#> 2  80          indegree - popularity               inPop     TRUE    FALSE
#> 3 644          reciprocity x indegree - popularity unspInt   TRUE    FALSE
#>   test  initialValue parm effect1 effect2
#> 1 FALSE          0   0     0       0     
#> 2 FALSE          0   0     0       0     
#> 3 FALSE          0   0    17      80     
myeff <- set_interaction(myeff, list("recip", "inPop"))
#>   effectNumber effectName                          shortName include fix  
#> 1  17          reciprocity                         recip     TRUE    FALSE
#> 2  80          indegree - popularity               inPop     TRUE    FALSE
#> 3 644          reciprocity x indegree - popularity unspInt   TRUE    FALSE
#>   test  initialValue parm effect1 effect2
#> 1 FALSE          0   0     0       0     
#> 2 FALSE          0   0     0       0     
#> 3 FALSE          0   0    17      80     
myeff
#>   effectName                          include fix   test  initialValue parm
#> 1 constant mynet rate (period 1)      TRUE    FALSE FALSE    4.69604   0   
#> 2 constant mynet rate (period 2)      TRUE    FALSE FALSE    4.32885   0   
#> 3 outdegree (density)                 TRUE    FALSE FALSE   -1.46770   0   
#> 4 reciprocity                         TRUE    FALSE FALSE    0.00000   0   
#> 5 indegree - popularity               TRUE    FALSE FALSE    0.00000   0   
#> 6 reciprocity x indegree - popularity TRUE    FALSE FALSE    0.00000   0   
#>   effect1 effect2
#> 1  0       0     
#> 2  0       0     
#> 3  0       0     
#> 4  0       0     
#> 5  0       0     
#> 6 17      80     
myeff <- set_interaction(myeff, list(egoX, altX, simX), covar1=c("alc", "alc", "alc"))
#>   effectNumber effectName                           shortName include fix  
#> 1 264          alc alter                            altX      FALSE   FALSE
#> 2 279          alc ego                              egoX      FALSE   FALSE
#> 3 325          alc similarity                       simX      FALSE   FALSE
#> 4 647          alc ego x alc alter x alc similarity unspInt   TRUE    FALSE
#>   test  initialValue parm effect1 effect2 effect3
#> 1 FALSE          0   0      0       0       0    
#> 2 FALSE          0   0      0       0       0    
#> 3 FALSE          0   0      0       0       0    
#> 4 FALSE          0   0    279     264     325    
myeff <- set_interaction(myeff, list(egoX, altX), covar1=c("alc", "sm"))
#>   effectNumber effectName         shortName include fix   test  initialValue
#> 1 279          alc ego            egoX      FALSE   FALSE FALSE          0  
#> 2 454          sm alter           altX      FALSE   FALSE FALSE          0  
#> 3 650          alc ego x sm alter unspInt   TRUE    FALSE FALSE          0  
#>   parm effect1 effect2
#> 1 0      0       0    
#> 2 0      0       0    
#> 3 0    279     454    
myeff <- set_interaction(myeff, list(recip, simX), covar1=c("", "alc"))
#>   effectNumber effectName                   shortName include fix   test 
#> 1  17          reciprocity                  recip     TRUE    FALSE FALSE
#> 2 325          alc similarity               simX      FALSE   FALSE FALSE
#> 3 653          reciprocity x alc similarity unspInt   TRUE    FALSE FALSE
#>   initialValue parm effect1 effect2
#> 1          0   0     0        0    
#> 2          0   0     0        0    
#> 3          0   0    17      325    
myeff
#>   effectName                           include fix   test  initialValue parm
#> 1 constant mynet rate (period 1)       TRUE    FALSE FALSE    4.69604   0   
#> 2 constant mynet rate (period 2)       TRUE    FALSE FALSE    4.32885   0   
#> 3 outdegree (density)                  TRUE    FALSE FALSE   -1.46770   0   
#> 4 reciprocity                          TRUE    FALSE FALSE    0.00000   0   
#> 5 indegree - popularity                TRUE    FALSE FALSE    0.00000   0   
#> 6 reciprocity x indegree - popularity  TRUE    FALSE FALSE    0.00000   0   
#> 7 alc ego x alc alter x alc similarity TRUE    FALSE FALSE    0.00000   0   
#> 8 alc ego x sm alter                   TRUE    FALSE FALSE    0.00000   0   
#> 9 reciprocity x alc similarity         TRUE    FALSE FALSE    0.00000   0   
#>   effect1 effect2 effect3
#> 1   0       0       0    
#> 2   0       0       0    
#> 3   0       0       0    
#> 4   0       0       0    
#> 5   0       0       0    
#> 6  17      80       0    
#> 7 279     264     325    
#> 8 279     454       0    
#> 9  17     325       0    
myeff <- set_effect(myeff, gwespFF, parameter=20)
#>   effectNumber effectName             shortName include fix   test 
#> 1 56           GWESP I -> K -> J (20) gwespFF   TRUE    FALSE FALSE
#>   initialValue parm
#> 1          0   20  
myeff <- set_interaction(myeff, list(recip, gwespFF))
#>   effectNumber effectName                           shortName include fix  
#> 1  17          reciprocity                          recip     TRUE    FALSE
#> 2  56          GWESP I -> K -> J (20)               gwespFF   TRUE    FALSE
#> 3 656          reciprocity x GWESP I -> K -> J (20) unspInt   TRUE    FALSE
#>   test  initialValue parm effect1 effect2
#> 1 FALSE          0    0    0       0     
#> 2 FALSE          0   20    0       0     
#> 3 FALSE          0    0   17      56     
myeff
#>    effectName                           include fix   test  initialValue parm
#> 1  constant mynet rate (period 1)       TRUE    FALSE FALSE    4.69604    0  
#> 2  constant mynet rate (period 2)       TRUE    FALSE FALSE    4.32885    0  
#> 3  outdegree (density)                  TRUE    FALSE FALSE   -1.46770    0  
#> 4  reciprocity                          TRUE    FALSE FALSE    0.00000    0  
#> 5  GWESP I -> K -> J (20)               TRUE    FALSE FALSE    0.00000   20  
#> 6  indegree - popularity                TRUE    FALSE FALSE    0.00000    0  
#> 7  reciprocity x indegree - popularity  TRUE    FALSE FALSE    0.00000    0  
#> 8  alc ego x alc alter x alc similarity TRUE    FALSE FALSE    0.00000    0  
#> 9  alc ego x sm alter                   TRUE    FALSE FALSE    0.00000    0  
#> 10 reciprocity x alc similarity         TRUE    FALSE FALSE    0.00000    0  
#> 11 reciprocity x GWESP I -> K -> J (20) TRUE    FALSE FALSE    0.00000    0  
#>    effect1 effect2 effect3
#> 1    0       0       0    
#> 2    0       0       0    
#> 3    0       0       0    
#> 4    0       0       0    
#> 5    0       0       0    
#> 6    0       0       0    
#> 7   17      80       0    
#> 8  279     264     325    
#> 9  279     454       0    
#> 10  17     325       0    
#> 11  17      56       0    
(myeff <- set_effect(myeff, gwespFF, parameter=69, include=FALSE))
#>   effectNumber effectName             shortName include fix   test 
#> 1 56           GWESP I -> K -> J (69) gwespFF   FALSE   FALSE FALSE
#>   initialValue parm
#> 1          0   69  
#>    effectName                           include fix   test  initialValue parm
#> 1  constant mynet rate (period 1)       TRUE    FALSE FALSE    4.69604   0   
#> 2  constant mynet rate (period 2)       TRUE    FALSE FALSE    4.32885   0   
#> 3  outdegree (density)                  TRUE    FALSE FALSE   -1.46770   0   
#> 4  reciprocity                          TRUE    FALSE FALSE    0.00000   0   
#> 5  indegree - popularity                TRUE    FALSE FALSE    0.00000   0   
#> 6  reciprocity x indegree - popularity  TRUE    FALSE FALSE    0.00000   0   
#> 7  alc ego x alc alter x alc similarity TRUE    FALSE FALSE    0.00000   0   
#> 8  alc ego x sm alter                   TRUE    FALSE FALSE    0.00000   0   
#> 9  reciprocity x alc similarity         TRUE    FALSE FALSE    0.00000   0   
#> 10 reciprocity x GWESP I -> K -> J (20) TRUE    FALSE FALSE    0.00000   0   
#>    effect1 effect2 effect3
#> 1    0       0       0    
#> 2    0       0       0    
#> 3    0       0       0    
#> 4    0       0       0    
#> 5    0       0       0    
#> 6   17      80       0    
#> 7  279     264     325    
#> 8  279     454       0    
#> 9   17     325       0    
#> 10  17      56       0    
myeff <- set_interaction(myeff, list(recip, gwespFF))
#>   effectNumber effectName                           shortName include fix  
#> 1  17          reciprocity                          recip     TRUE    FALSE
#> 2  56          GWESP I -> K -> J (69)               gwespFF   FALSE   FALSE
#> 3 656          reciprocity x GWESP I -> K -> J (69) unspInt   TRUE    FALSE
#>   test  initialValue parm effect1 effect2
#> 1 FALSE          0    0    0       0     
#> 2 FALSE          0   69    0       0     
#> 3 FALSE          0    0   17      56     
myeff
#>    effectName                           include fix   test  initialValue parm
#> 1  constant mynet rate (period 1)       TRUE    FALSE FALSE    4.69604   0   
#> 2  constant mynet rate (period 2)       TRUE    FALSE FALSE    4.32885   0   
#> 3  outdegree (density)                  TRUE    FALSE FALSE   -1.46770   0   
#> 4  reciprocity                          TRUE    FALSE FALSE    0.00000   0   
#> 5  indegree - popularity                TRUE    FALSE FALSE    0.00000   0   
#> 6  reciprocity x indegree - popularity  TRUE    FALSE FALSE    0.00000   0   
#> 7  alc ego x alc alter x alc similarity TRUE    FALSE FALSE    0.00000   0   
#> 8  alc ego x sm alter                   TRUE    FALSE FALSE    0.00000   0   
#> 9  reciprocity x alc similarity         TRUE    FALSE FALSE    0.00000   0   
#> 10 reciprocity x GWESP I -> K -> J (69) TRUE    FALSE FALSE    0.00000   0   
#>    effect1 effect2 effect3
#> 1    0       0       0    
#> 2    0       0       0    
#> 3    0       0       0    
#> 4    0       0       0    
#> 5    0       0       0    
#> 6   17      80       0    
#> 7  279     264     325    
#> 8  279     454       0    
#> 9   17     325       0    
#> 10  17      56       0    
```
