# Function to construct selection tables for SAOMs

The function `selectionTable` constructs a selection table which may be
helpful for the interpretation of results for network dynamics, for an
estimation result represented by a `sienaFit` object created by
[`siena`](https://stocnet.github.io/rsiena/reference/siena.md).  
The functions `interpret_selection` and `selectionTable` are
identical.  
The first of these names is preferred, the other is kept for backward
compatibility.

## Usage

``` r
# S3 method for class 'sienaFit'
interpret_selection(x, xd, name, vname,
    as.matrix=FALSE,levls=NULL, levls.alt=levls,
    nfirst=x$nwarm+1, multiplier=1,
    include.endow=FALSE, include.creation=FALSE,
    silent=FALSE, ...)
    
selectionTable(x, xd, name, vname,
    as.matrix=FALSE,levls=NULL, levls.alt=levls,
    nfirst=x$nwarm+1, multiplier=1,
    include.endow=FALSE, include.creation=FALSE,
    silent=FALSE)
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
  a [`siena`](https://stocnet.github.io/rsiena/reference/siena.md) data
  set used to produce `x`.  
  If `x` is of class
  [`sienaMeta`](https://stocnet.github.io/rsiena/reference/meta_siena.md)
  or `sienaBayesFit`, one of the data sets used to produce `x`;
  preferable a representative one.

- name:

  character string: name of network dependent variable.

- vname:

  character string: name of actor covariate (should be centered!).

- as.matrix:

  boolean: will the table be returned as a matrix.

- levls:

  levels for ego.

- levls.alt:

  levels for alter.

- nfirst:

  If of class `sienaBayesFit`: first run in posterior sample used for
  constructing the table.

- multiplier:

  multiplier for the range of the actor covariate.

- include.endow:

  boolean, used only for models utilizing selection and endowment
  effects: by specifying `include.endow=TRUE`, the sum of evaluation and
  endowment effects is used.

- include.creation:

  boolean, used only for models utilizing selection and creation
  effects: by specifying `include.creation=TRUE`, the sum of evaluation
  and creation effects is used.

- silent:

  boolean; if `FALSE`, some information is reproduced at the console.

- ...:

  Other arguments.

## Details

This functions is used for constructing selection tables for the
interpretation of results for network dynamics obtained with the
`RSiena` or `multiSiena` packages.

In matrix form, each row corresponds to ego's value of the covariate,
and each column to alter's value. The table entries are the joint
contributions of covariate effects to the objective function, for this
covariate and for the combinations of ego and alter values. Effects
currently implemented are `"altX"`, `"altSqX"`, `"egoX"`, `"egoSqX"`,
`"egoXaltX"`, `"simX"`, `"diffX"`, `"diffSqX"`, `"higher"`, `"sameX"`,
`"egoDiffX"`, and `"egoPlusAltX"`.  

If `levls` is `NULL` (the default), the levels of ego's behavior are
taken as the integer range of the dependent actor variable. In most
applications `levls.alt` will be the same as `levls`, in which case it
does not have to be specified.

The `multiplier` is used in case the variable `vname` has a different
natural scale, and the values for ego and alter as reported should be
multiplied. The values given for `levls` and `levls.alt` are before this
multiplication, i.e., they are the values as in the data set.

The data set `xd` is only used to get the means and similarity means
which are subtracted somewhere in the effects.

This function has its own print method.  
It can be plotted by package `autograph`.

## Value

An object of class `selectionTable`.  
If `as.matrix=TRUE`, this object is a matrix; if `as.matrix=FALSE` (the
default), it is a data frame, where the rows are all combinations of
`levls` and `levls.alt`, and the columns:

- ego:

  ego's values as a factor;

- vego:

  the values `levls`

- valter:

  the values `levls.alt`

- select:

  the value of the selection table.

  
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
mycov <- as_covariate_rsiena(s50a[,1])
mydata <- make_data_rsiena(mynet, mycov)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, simX, covar1="mycov")
#>   effectNumber effectName       shortName include fix   test  initialValue parm
#> 1 323          mycov similarity simX      TRUE    FALSE FALSE          0   0   
myalgo <- set_algorithm_saom(nsub=2, n3=100, seed=1291)
# nsub=2, n3=100 is used here for having a brief computation, not for practice.
(ans <- siena(mydata, effects=myeff, control_algo=myalgo, 
                                            silent=TRUE, batch=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                               Estimate   Standard   Convergence 
#>                                            Error      t-ratio   
#> 
#> Rate parameters: 
#>   0       Rate parameter       5.5267  ( 0.7768   )             
#> 
#> Other parameters: 
#>   1. eval outdegree (density) -2.2819  ( 0.1418   )    0.0870   
#>   2. eval reciprocity          2.4011  ( 0.2575   )    0.0810   
#>   3. eval mycov similarity     1.0865  ( 0.4479   )   -0.0658   
#> 
#> Overall maximum convergence ratio:    0.1388 
#> 
#> 
#> Total of 638 iteration steps.
#> 
interpret_selection(ans, mydata, "mynet", "mycov")
#> Dependent network mynet ; actor variable mycov .
#> Parameters found are
#>   simX 
#> 1.0865 
#> Check that these parameter values are correct!
#> The subtracted mean value of mycov is 2.88 .
#> The subtracted similarity mean value of mycov is 0.6865306 .
#>            1          2          3          4          5
#> 1  0.3405846  0.0689595 -0.2026656 -0.4742906 -0.7459157
#> 2  0.0689595  0.3405846  0.0689595 -0.2026656 -0.4742906
#> 3 -0.2026656  0.0689595  0.3405846  0.0689595 -0.2026656
#> 4 -0.4742906 -0.2026656  0.0689595  0.3405846  0.0689595
#> 5 -0.7459157 -0.4742906 -0.2026656  0.0689595  0.3405846
```
