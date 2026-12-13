# Present several fitted Stochastic Actor-oriented models

Function `combi_sienaFit` presents results of several
[`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
objects next to each other.  
It is accompanied by a method to print the result.

## Usage

``` r
combi_sienaFit(anslist, sig=TRUE, shortenNames=FALSE)
   # S3 method for class 'combi_sienaFit'
print(x, d=3, tf=TRUE, ...)
```

## Arguments

- anslist:

  List of
  [`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  objects, produced by calls to
  [`siena`](https://stocnet.github.io/rsiena/reference/siena.md).

- sig:

  Logical: should symbols (daggers and asterisks) be added to indicate
  significance levels for the parameter estimates?

- shortenNames:

  Logical. Should the effect names be shortened?

- x:

  A `data.frame` of class `combi_sienaFit`.

- d:

  The number of decimal places to be used in `print.combi_sienaFit`.

- tf:

  Logical: "theta first", should the columns of the printed `x` be
  ordered such that the theta estimates (parameters) come first?

- ...:

  Optional arguments to the `print.data.frame` method.

## Details

Function `combi_sienaFit` requires input of a list of
[`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
objects. It produces a `data.frame` containing the estimates and
standard errors for the
[`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
objects in the list, and if `sig=TRUE`, also the significance symbols.  
It can combine results with different model specifications, and then
gives the value `-9` for the estimates and standard errors of effects
that are not included in the
[`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
object; this to distinguish them from `NA`, which is given for effects
that are included but with `fix=TRUE, test=TRUE`.  
Results of `combi_sienaFit` are of class `combi_sienaFit`.  
The function `print.combi_sienaFit` can be used to print the result, and
will give blank spaces for the `-9` values. Requesting
`shortenNames=TRUE` will give ugly but shorter effect names.

## Value

A `data.frame` of class `combi_sienaFit`.  
Further see `details` above.

## References

<https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Tom Snijders

## See also

[`siena`](https://stocnet.github.io/rsiena/reference/siena.md),
[`meta_siena`](https://stocnet.github.io/rsiena/reference/meta_siena.md)

## Examples

``` r
mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mydata1 <- make_data_rsiena(friends=mynet1)
mydata2 <- make_data_rsiena(friends=mynet2)
myeff1 <- make_specification(mydata1)
myeff2 <- make_specification(mydata2)
myeff1 <- set_effect(myeff1, list(outAct, inPop))
#>   effectNumber effectName            shortName include fix   test  initialValue
#> 1  77          indegree - popularity inPop     TRUE    FALSE FALSE          0  
#> 2 114          outdegree - activity  outAct    TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
#> 2 0   
myeff2 <- set_effect(myeff2, list(outAct, inPop))
#>   effectNumber effectName            shortName include fix   test  initialValue
#> 1  77          indegree - popularity inPop     TRUE    FALSE FALSE          0  
#> 2 114          outdegree - activity  outAct    TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
#> 2 0   
myalgo <- set_algorithm_saom(nsub=2, n3=100, seed=126)
# nsub=2, n3=100 is used here for having a brief computation, not for practice.
(ans20 <- siena(mydata2, effects=myeff2, control_algo=myalgo,
                                            silent=TRUE, batch=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                 Estimate   Standard   Convergence 
#>                                              Error      t-ratio   
#> 
#> Rate parameters: 
#>   0       Rate parameter         4.6236  ( 0.6578   )             
#> 
#> Other parameters: 
#>   1. eval outdegree (density)   -2.8097  ( 0.5251   )   -0.0908   
#>   2. eval reciprocity            3.3251  ( 0.4161   )   -0.0958   
#>   3. eval indegree - popularity  0.0088  ( 0.0826   )   -0.0955   
#>   4. eval outdegree - activity   0.0393  ( 0.0602   )   -0.0764   
#> 
#> Overall maximum convergence ratio:    0.1090 
#> 
#> 
#> Total of 445 iteration steps.
#> 
myeff2 <- set_effect(myeff2, reciAct)
#>   effectNumber effectName                  shortName include fix   test 
#> 1 129          rec.degree^(1/1) - activity reciAct   TRUE    FALSE FALSE
#>   initialValue parm
#> 1          0   1   
(ans1 <- siena(mydata1, effects=myeff1, control_algo=myalgo,
                                            silent=TRUE, batch=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                 Estimate   Standard   Convergence 
#>                                              Error      t-ratio   
#> 
#> Rate parameters: 
#>   0       Rate parameter         5.6840  ( 0.9131   )             
#> 
#> Other parameters: 
#>   1. eval outdegree (density)   -2.3257  ( 0.3449   )   -0.1009   
#>   2. eval reciprocity            2.4902  ( 0.2655   )   -0.0543   
#>   3. eval indegree - popularity  0.0746  ( 0.0639   )   -0.0284   
#>   4. eval outdegree - activity  -0.0341  ( 0.0514   )   -0.1286   
#> 
#> Overall maximum convergence ratio:    0.2371 
#> 
#> 
#> Total of 563 iteration steps.
#> 
(ans2 <- siena(mydata2, effects=myeff2, control_algo=myalgo,
                                            silent=TRUE, batch=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                       Estimate   Standard   Convergence 
#>                                                    Error      t-ratio   
#> 
#> Rate parameters: 
#>   0       Rate parameter               4.6564  ( 0.6069   )             
#> 
#> Other parameters: 
#>   1. eval outdegree (density)         -2.8883  ( 0.7025   )    0.0524   
#>   2. eval reciprocity                  3.4955  ( 1.0971   )    0.0597   
#>   3. eval indegree - popularity        0.0094  ( 0.0870   )    0.0128   
#>   4. eval outdegree - activity         0.0685  ( 0.2219   )   -0.0102   
#>   5. eval rec.degree^(1/1) - activity -0.0520  ( 0.3995   )    0.0036   
#> 
#> Overall maximum convergence ratio:    0.1948 
#> 
#> 
#> Total of 552 iteration steps.
#> 
# For the two data sets, combine three models:
comb <- combi_sienaFit(list(ans1, ans20, ans2))
comb
#>                                th1    th2    th3    se1    se2   se3 signif1
#> outdegree (density)         -2.326 -2.810 -2.888  0.345  0.525 0.702     ***
#> reciprocity                  2.490  3.325  3.496  0.265  0.416 1.097     ***
#> indegree - popularity        0.075  0.009  0.009  0.064  0.083 0.087        
#> outdegree - activity        -0.034  0.039  0.068  0.051  0.060 0.222        
#> rec.degree^(1/1) - activity               -0.052               0.399        
#>                             signif2 signif3
#> outdegree (density)             ***     ***
#> reciprocity                     ***     ** 
#> indegree - popularity                      
#> outdegree - activity                       
#> rec.degree^(1/1) - activity                
#> [1] † p < 0.1; * p < 0.05; ** p < 0.01; *** p < 0.001
print(comb, tf=FALSE)
#>                                th1 signif1    se1    th2 signif2    se2    th3
#> outdegree (density)         -2.326     ***  0.345 -2.810     ***  0.525 -2.888
#> reciprocity                  2.490     ***  0.265  3.325     ***  0.416  3.496
#> indegree - popularity        0.075          0.064  0.009          0.083  0.009
#> outdegree - activity        -0.034          0.051  0.039          0.060  0.068
#> rec.degree^(1/1) - activity                                             -0.052
#>                             signif3   se3
#> outdegree (density)             *** 0.702
#> reciprocity                     **  1.097
#> indegree - popularity               0.087
#> outdegree - activity                0.222
#> rec.degree^(1/1) - activity         0.399
#> [1] † p < 0.1; * p < 0.05; ** p < 0.01; *** p < 0.001
```
