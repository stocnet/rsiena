# Function to construct influence tables for SAOMs

The function `influenceTable` constructs influence tables which may be
helpful for the interpretation of results for network and behavior
dynamics, for an estimation result represented by a `sienaFit` object
created by
[`siena`](https://stocnet.github.io/rsiena/reference/siena.md).  
The functions `interpret_influence` and `influenceTable` are
identical.  
The first of these names is preferred, the other is kept for backward
compatibility.

## Usage

``` r
# S3 method for class 'sienaFit'
interpret_influence(x, xd, netname, behname,
    as.matrix=FALSE, levls=NULL, levls.alt=levls,
    out.ego=1, silent=FALSE, nfirst=x$nwarm+1,
    include.endow=FALSE, include.creation=FALSE, ...)

influenceTable(x, xd, netname, behname,
    as.matrix=FALSE, levls=NULL, levls.alt=levls,
    out.ego=1, silent=FALSE, nfirst=x$nwarm+1,
    include.endow=FALSE, include.creation=FALSE)
```

## Arguments

- x:

  An object of class
  [`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md),
  produced by a call to
  [`siena`](https://stocnet.github.io/rsiena/reference/siena.md) for a
  model including a behavioral dependent variable; or an object of class
  [`sienaMeta`](https://stocnet.github.io/rsiena/reference/meta_siena.md),
  produced by a call to
  [`meta_siena`](https://stocnet.github.io/rsiena/reference/meta_siena.md);
  or an object of class `sienaBayesFit`, produced by a call to
  `sienaBayes`.

- xd:

  If `x` is of class
  [`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md),
  a
  [`sienadata`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md)
  data set used to produce `x`.  
  If `x` is of class
  [`sienaMeta`](https://stocnet.github.io/rsiena/reference/meta_siena.md)
  or `sienaBayesFit`, one of the data sets used to produce `x`;
  preferable a representative one.

- netname:

  character string: name of network dependent variable.

- behname:

  character string: name of behavior dependent variable.

- as.matrix:

  boolean: will the table be returned as a matrix.

- levls:

  levels for ego.

- levls.alt:

  levels for alter.

- out.ego:

  presumed outdegree of ego for effects `totSim` and `totAlt`.

- silent:

  boolean; if `FALSE`, the parameters taken from `x` are reproduced at
  the console.

- nfirst:

  If `x` is of class `sienaBayesFit`: first run in posterior sample used
  for constructing the table.

- include.endow:

  boolean, used only for models utilizing influence and endowment
  effects: by specifying `include.endow=TRUE`, \# the sum of evaluation
  and endowment effects is used.

- include.creation:

  boolean, used only for models utilizing influence and creation
  effects: by specifying `include.creation=TRUE`, \# the sum of
  evaluation and creation effects is used.

- ...:

  Other arguments.

## Details

This functions is used for constructing influence tables for the
interpretation of results for network and behavior dynamics obtained
with the `RSiena` or `multiSiena` packages.

In matrix form, each row corresponds to a given average behavior of the
alters, to whom the focal actor (ego) is connected by an outgoing tie;
the columns are the different potential values of ego’s own behavior.
The rows are for the values in `levls.alt`, the columns for the values
in `levls`.

If `levls` is `NULL` (the default), the levels of ego's behavior are
taken as the integer range of the dependent actor variable. In most
applications `levls.alt` will be the same as `levls`, in which case it
does not have to be specified.

The data set `xd` is only used to get means and ranges which are used
somewhere in the effects.

This function has its own print method.  
It can be plotted by package `autograph`.

## Value

An object of class `influenceTable`.  
This represents the joint contribution to the evaluation function of
effects `"linear"`, `"quad"`, `"avAlt"`, `"avSim"`, `"totAlt"`,
`"totSim"`, `"avAttHigher"`, `"avAttLower"`, `"threshold"`,
`"threshold2"`, `"threshold3"`, and `"threshold4"`.  
If `as.matrix=TRUE`, the object is a matrix; if `as.matrix=FALSE` (the
default), it is a data frame, where the rows are all combinations of
`levls` and `levls.alt`, and the columns:

- alter:

  alter's values as a factor;

- zalter:

  the values `levls.alt`

- zego:

  the values `levls`

- select:

  the value of the influence table.

  
This object has an attribute `quad`, which specifies whether the plot
will be a quadratic function.

## References

<https://www.stats.ox.ac.uk/~snijders/siena/>  
See the manual, Sections 14.2 and 14.4.

## Author

Tom Snijders

## See also

[`siena`](https://stocnet.github.io/rsiena/reference/siena.md),
[`meta_siena`](https://stocnet.github.io/rsiena/reference/meta_siena.md)

## Examples

``` r
mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mybeh  <- as_dependent_rsiena(s50a[,1:2], type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, avAlt, depvar="mybeh", covar1="mynet")
#>   effectNumber effectName          shortName include fix   test  initialValue
#> 1 588          mybeh average alter avAlt     TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
myalgo <- set_algorithm_saom(nsub=2, n3=100, seed=1291)
# nsub=2, n3=100 is used here for having a brief computation, not for practice.
(ans <- siena(mydata, effects=myeff, control_algo=myalgo, 
                                            silent=TRUE, batch=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                      Estimate   Standard   Convergence 
#>                                                   Error      t-ratio   
#> Network Dynamics 
#>   1. rate basic rate parameter mynet  5.4029  ( 1.1064   )   -0.2470   
#>   2. eval outdegree (density)        -2.2406  ( 0.1819   )   -0.1748   
#>   3. eval reciprocity                 2.4464  ( 0.2994   )   -0.1052   
#> 
#> Behavior Dynamics
#>   4. rate rate mybeh period 1         1.2685  ( 0.4779   )    0.0731   
#>   5. eval mybeh linear shape          0.3194  ( 0.2398   )    0.1182   
#>   6. eval mybeh quadratic shape      -0.2731  ( 0.3906   )   -0.0416   
#>   7. eval mybeh average alter         0.9782  ( 1.2374   )   -0.0294   
#> 
#> Overall maximum convergence ratio:    0.3031 
#> 
#> 
#> Total of 641 iteration steps.
#> 
interpret_influence(ans, mydata, "mynet", "mybeh")
#> Network mynet ; dependent behavior mybeh .
#> Parameters found are
#>  linear    quad   avAlt 
#>  0.3194 -0.2731  0.9782 
#> Levels of alter refer to average values of alter's behavior.
#> 
#> 
#>            1          2            3           4          5
#> 1  2.1567541  1.3432872 -0.016299155 -1.92200494 -4.3738302
#> 2  0.2101194  0.3748609 -0.006517071 -0.93401449 -2.4076314
#> 3 -1.7365152 -0.5935654  0.003265013  0.05397596 -0.4414326
#> 4 -3.6831499 -1.5619917  0.013047096  1.04196641  1.5247663
#> 5 -5.6297845 -2.5304179  0.022829180  2.02995686  3.4909651
```
