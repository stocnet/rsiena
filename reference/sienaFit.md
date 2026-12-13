# Methods for processing sienaFit objects, produced by [`siena`](https://stocnet.github.io/rsiena/reference/siena.md)

`print`, `summary`, `coef`, `vcov`, and `xtable` methods for `sienaFit`
and `coef_siena` objects.

## Usage

``` r
# S3 method for class 'sienaFit'
print(x, tstat=TRUE, ...)

# S3 method for class 'sienaFit'
summary(object, ...)

# S3 method for class 'summary.sienaFit'
print(x, matrices=TRUE, ...)

# S3 method for class 'sienaFit'
coef(object, dropRates=TRUE, shortenNames=FALSE, ...)

# S3 method for class 'sienaFit'
coefficients(object, dropRates=TRUE, shortenNames=FALSE, ...)

# S3 method for class 'coef_siena'
print(x, digits=4, ...)

# S3 method for class 'sienaFit'
vcov(object, dropRates=TRUE, shortenNames=FALSE, ...)

# S3 method for class 'sienaFit'
write_result(x, type="tex",
    fileName=NULL,
    vertLine=TRUE, tstatPrint=FALSE, sig=FALSE, d=3, ...)

# S3 method for class 'sienaFit'
xtable(x, caption = NULL, label = NULL, align = NULL,
    digits = NULL, display = NULL, ...)

siena_table(x, type="tex",
    fileName=NULL,
    vertLine=TRUE, tstatPrint=FALSE, sig=FALSE, d=3, nfirst=NULL)
```

## Arguments

- x:

  An object of class `sienaFit`, or `summary.sienaFit` as appropriate.
  For `siena_table`, objects of class `sienaBayes` are also permitted.
  For `print.coef_siena`, an object of class `coef_siena`.

- object:

  An object of class `sienaFit`, produced by
  [`siena`](https://stocnet.github.io/rsiena/reference/siena.md). For
  `siena_table`, objects of class `sienaBayes` are also permitted.

- dropRates:

  Logical. Should the results for the basic rate parameters also be
  given?

- shortenNames:

  Logical. Should the effect names be shortened?

- matrices:

  Boolean: whether also to print in the summary the covariance matrix of
  the estimates, the derivative matrix of expected statistics X by
  parameters, and the covariance matrix of the statistics.

- tstat:

  Boolean: if this is NULL, the t-statistics for convergence will not be
  added to the report.

- type:

  Type of output to produce; must be either `"tex"` or `"html"`.

- fileName:

  Name of the file; defaults to the name of the `sienaFit` object. ""
  indicates output to the console.

- vertLine:

  Boolean: add vertical lines separating the columns in `siena_table`.

- tstatPrint:

  Boolean: add a column of significance t values (parameter
  estimate/standard error estimate) to `siena_table`.

- sig:

  Boolean: adds symbols (daggers and asterisks) indicating significance
  levels for the parameter estimates to `siena_table`.

- d:

  The number of decimal places used in `siena_table`.

- caption:

  See documentation for
  [`xtable`](https://rdrr.io/pkg/xtable/man/xtable.html).

- label:

  See documentation for
  [`xtable`](https://rdrr.io/pkg/xtable/man/xtable.html).

- align:

  See documentation for
  [`xtable`](https://rdrr.io/pkg/xtable/man/xtable.html).

- digits:

  Number of digits to be printed. Also see documentation for
  [`xtable`](https://rdrr.io/pkg/xtable/man/xtable.html).

- display:

  See documentation for
  [`xtable`](https://rdrr.io/pkg/xtable/man/xtable.html)

- nfirst:

  Only relevant for the `multiSiena` package.

- ...:

  Add extra parameters for
  [`print.xtable`](https://rdrr.io/pkg/xtable/man/print.xtable.html)
  here. e.g. `type`, `file`.

## Value

Function `coef.sienaFit` gives the estimated parameters, and
`vcov.sienaFit` their estimated variance-covariance matrix. Function
`coefficients.sienaFit` is an alias for `coef.sienaFit`.

The function `print.sienaFit` prints a table containing estimated
parameter values, standard errors and (optionally) `t`-statistics for
convergence.

Function `print.coef_siena` is used to print estimates from
[`siena`](https://stocnet.github.io/rsiena/reference/siena.md) or
[`estimate_onestep`](https://stocnet.github.io/rsiena/reference/siena.md).

Function `print.coef_sienaFit` gives the estimated parameters, and
`vcov.sienaFit` their estimated variance-covariance matrix. Function
`coefficients.sienaFit` is an alias for `coef.sienaFit`.

The function `summary.sienaFit` prints a table containing estimated
parameter values, standard errors and t-statistics for convergence
together with the covariance matrix of the estimates, the derivative
matrix of expected statistics `X` by parameters, and the covariance
matrix of the expected statistics `X`.

The function `xtable.sienaFit` creates an object of class
`xtable.sienaFit` which inherits from class `xtable` and passes an extra
arguments to the `print.xtable`.

The function `siena_table` outputs a latex or html table of the
estimates and standards errors of a `sienaFit` object. The table will be
written to a file in the current directory and has a footnote reporting
the maximum of the convergence t-ratios. Endowment or creation effects
will be denoted, respectively, by 'maintenance' or 'creation'.

See the manual for how to import the html tables easily into MS-Word.

## References

See <https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Ruth Ripley, Charlotte Greenan, Tom Snijders

## See also

[`xtable`](https://rdrr.io/pkg/xtable/man/xtable.html),
[`print.xtable`](https://rdrr.io/pkg/xtable/man/print.xtable.html),
[`combi_sienaFit`](https://stocnet.github.io/rsiena/reference/combi_sienaFit.md),
[`siena`](https://stocnet.github.io/rsiena/reference/siena.md)

## Examples

``` r
myalgorithm <- set_algorithm_saom(nsub=2, n3=100)
mynet <-  as_dependent_rsiena(array(c(tmp3, tmp4), dim=c(32, 32, 2)))
mydata <- make_data_rsiena(mynet)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, outAct)
#>   effectNumber effectName           shortName include fix   test  initialValue
#> 1 114          outdegree - activity outAct    TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
ans <- siena(mydata, effects=myeff,
                     control_algo=myalgorithm, batch=TRUE)
ans
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                Estimate   Standard   Convergence 
#>                                             Error      t-ratio   
#> 
#> Rate parameters: 
#>   0       Rate parameter        3.1003  ( 0.4728   )             
#> 
#> Other parameters: 
#>   1. eval outdegree (density)  -1.7612  ( 0.2850   )   0.1071    
#>   2. eval reciprocity           1.9329  ( 0.4501   )   0.0772    
#>   3. eval outdegree - activity  0.0470  ( 0.0174   )   0.0704    
#> 
#> Overall maximum convergence ratio:    0.1156 
#> 
#> 
#> Total of 579 iteration steps.
#> 
coef(ans)
#>                        coef 
#> outdegree (density)  -1.7612
#> reciprocity           1.9329
#> outdegree - activity  0.0470
round(vcov(ans), 4)
#>                      outdegree (density) reciprocity outdegree - activity
#> outdegree (density)               0.0812     -0.0741              -0.0037
#> reciprocity                      -0.0741      0.2026               0.0006
#> outdegree - activity             -0.0037      0.0006               0.0003
round(sqrt(diag(vcov(ans))), 4)
#>  outdegree (density)          reciprocity outdegree - activity 
#>               0.2850               0.4501               0.0174 
summary(ans)
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                Estimate   Standard   Convergence 
#>                                             Error      t-ratio   
#> 
#> Rate parameters: 
#>   0       Rate parameter        3.1003  ( 0.4728   )             
#> 
#> Other parameters: 
#>   1. eval outdegree (density)  -1.7612  ( 0.2850   )   0.1071    
#>   2. eval reciprocity           1.9329  ( 0.4501   )   0.0772    
#>   3. eval outdegree - activity  0.0470  ( 0.0174   )   0.0704    
#> 
#> Overall maximum convergence ratio:    0.1156 
#> 
#> 
#> Total of 579 iteration steps.
#> 
#> Covariance matrix of estimates (correlations below diagonal)
#> 
#>        0.081       -0.074       -0.004
#>       -0.578        0.203        0.001
#>       -0.742        0.080        0.000
#> 
#> Derivative matrix of expected statistics X by parameters:
#> 
#>       61.575       26.745      784.439
#>       21.931       18.545      272.010
#>      698.599      262.120    12089.931
#> 
#> Covariance matrix of X (correlations below diagonal):
#> 
#>       55.838       27.176      703.491
#>        0.668       29.600      307.853
#>        0.863        0.519    11907.452
if (FALSE) { # \dontrun{
xtable(ans, type="html", file="ans.html")
write_result(ans, type="html", tstat=TRUE, d=2)
} # }
```
