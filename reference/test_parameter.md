# Wald and score tests for RSiena results

These functions test parameters in RSiena results estimated by
[`siena`](https://stocnet.github.io/rsiena/reference/siena.md). Tests
can be Wald-type (if the parameters were estimated) or score-type tests
(if the parameters were fixed and tested).  
The function `test_parameter` chooses among the functions `Wald.RSiena`,
`Multipar.RSiena`, `testSame.RSiena`, and `score.Test`, based on the
input given. The export of the latter three functions is superfluous,
but they are kept for backward compatibility.

## Usage

``` r
# S3 method for class 'sienaFit'
test_parameter(x, method=NULL, tested=NULL, tested2=NULL, ...)

Wald.RSiena(A, x)

Multipar.RSiena(x, tested)

testSame.RSiena(x, e1, e2)

score.Test(x, tested=x$test, onestep=FALSE)
```

## Arguments

- x:

  An object of class
  [`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md),
  resulting from a call to
  [`siena`](https://stocnet.github.io/rsiena/reference/siena.md)`.`

- method:

  `NULL`, `"all"`, `"same"`, or `"score"`.

- tested:

  One number or a vector of numbers between 1 and `p`, where `p = x$pp`,
  the number of parameters in `x` excluding the basic rate parameters
  used for conditional estimation; these indicate the tested parameters.
  Can also be a logical vector, of length `p`;  
  or, for `test_parameter`, a `k` \* `p` matrix;  
  or, still for `method="score"`, a logical vector for which
  `all(tested)` evaluates to `TRUE`.

- tested2:

  A single number or vector as mentioned for `tested`; these two
  parameters are tested for equality for `method = "same"`.

- A:

  A `k` \* `p` matrix, where `p = ans$pp`, the number of parameters in
  `ans` excluding the basic rate parameters used for conditional
  estimation.

- e1,e2:

  Each an integer number between 1 and `p`, or a vector of such numbers;
  the hypothesis tested is that the parameters for effects with number/s
  `e1` are equal to those in `e2`.

- onestep:

  Boolean. Whether also to compute the one-step estimates.

- ...:

  Additional arguments (currently not used.)

## Details

The tests for `test_parameter`, `Wald.RSiena`, `Multipar.RSiena`, and  
`testSame.RSiena` are Wald-type tests (but see below for
`test_parameter` with `method=score`.  
For `test_parameter` and `Wald.RSiena`, if `tested` is a matrix `A`, the
hypothesis tested is \\A\theta = 0\\, where \\\theta\\ is the parameter
estimated in the process leading to `x`.  
For `test_parameter` and `Multipar.RSiena` if `tested` is a number or
vector, a multivariate (i.e., simultaneous) test is given of the
hypothesis that the parameters mentioned in `tested` are 0.

For `test_parameter` if `method="all"`, a test is given of all estimated
parameters in the model.

For `test_parameter` if `method="same"`, the items `"tested"` and
`"tested2"` should be single numbers or vectors of equal length, and the
test of equality of the corresponding two parameters is given.

For `test_parameter` if `method="score"`, and for `score.Test`, the
parameters with numbers in `"tested"` should all be used in `x` as
fixed-and-tested parameters, and the multivariate score test of these
parameters is given of the hypothesis that the tested parameters have
the value indicated in the effects object used for obtaining `x`;  
if `method="score"` and `all{tested}` evaluates to TRUE, all fixed
parameters are tested.

The numbering of parameters is as in `print(x)`; if conditional
estimation was used, numbered as the 'Other parameters').

These tests should be carried out only when convergence is adequate
(overall maximum convergence ratio less than 0.25 and all *t*-ratios for
convergence less than 0.1 in absolute value).

These functions have their own print method, see
[`print.sienaTest`](https://stocnet.github.io/rsiena/reference/print.sienaTest.md).

## Value

An object of class `sienaTest`, which is a list with elements:

- chisquare: :

  The test statistic, assumed to have a chi-squared null distribution.

- df: :

  The degrees of freedom.

- pvalue: :

  The associated *p*-value.

- onesided: :

  For `df`=1, the onesided test statistic.

- efnames: :

  For `Multipar.RSiena` and `score.Test`, the names of the tested
  effects.

## References

See the manual and <https://www.stats.ox.ac.uk/~snijders/siena/>

M. Schweinberger (2012). Statistical modeling of network panel data:
Goodness-of-fit. *British Journal of Statistical and Mathematical
Psychology* **65**, 263–281.

## Author

Tom Snijders

## See also

[`siena`](https://stocnet.github.io/rsiena/reference/siena.md),
[`print.sienaTest`](https://stocnet.github.io/rsiena/reference/print.sienaTest.md)

## Examples

``` r
myalgo <- set_algorithm_saom(nsub=1, n3=40, seed=1777)
# nsub=1 and n3=40 is used here for having a brief computation,
# not for practice.
mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, list(gwespFF,gwespFB))
#>   effectNumber effectName            shortName include fix   test  initialValue
#> 1 53           GWESP I -> K -> J (#) gwespFF   TRUE    FALSE FALSE          0  
#> 2 59           GWESP I -> K <- J (#) gwespFB   TRUE    FALSE FALSE          0  
#>   parm
#> 1 69  
#> 2 69  
myeff <- set_effect(myeff, list(outAct, outPop), fix=TRUE, test=TRUE)
#>   effectNumber effectName                shortName include fix  test
#> 1  89          outdegree - popularity(#) outPop    TRUE    TRUE TRUE
#> 2 114          outdegree - activity      outAct    TRUE    TRUE TRUE
#>   initialValue parm
#> 1          0   1   
#> 2          0   0   
(ans <- siena(mydata, effects=myeff, control_algo=myalgo, batch=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                     Estimate   Standard   Convergence 
#>                                                  Error      t-ratio   
#> 
#> Rate parameters: 
#>   0       Rate parameter             5.9755  ( 0.9261   )             
#> 
#> Other parameters: 
#>   1. eval outdegree (density)       -2.6735  ( 0.1485   )   -0.2716   
#>   2. eval reciprocity                2.1133  ( 0.5430   )   -0.1214   
#>   3. eval GWESP I -> K -> J (69)    -0.4737  ( 2.0915   )   -0.4755   
#>   4. eval GWESP I -> K <- J (69)     1.9653  ( 1.7822   )   -0.3963   
#>   5. eval outdegree - popularity(1)  0.0000  (     NA   )    0.4710   
#>   6. eval outdegree - activity       0.0000  (     NA   )    0.3819   
#> 
#> Overall maximum convergence ratio:    1.2677 
#> 
#> 
#> Score test for 2 parameters:
#> chi-squared = 14.16, p = 0.0008.
#> 
#> Total of 122 iteration steps.
#> 
test_parameter(ans, tested=3)
#> Tested effects:
#>  GWESP I -> K -> J (69) 
#> chi-squared = 0.05, d.f. = 1; standard error = 2.091; one-sided Z = -0.23; two-sided p = 0.821. 
A <- matrix(0, 2, 6)
A[1, 3] <- 1
A[2, 4] <- 1
(wa <- test_parameter(ans, tested=A))
#> chi-squared = 52.03, d.f. = 2; two-sided p < 0.001. 
wa
#> chi-squared = 52.03, d.f. = 2; two-sided p < 0.001. 
# An alternative specification of the above is:
test_parameter(ans, tested=c(3, 4))
#> Tested effects:
#>  GWESP I -> K -> J (69) 
#>  GWESP I -> K <- J (69) 
#> chi-squared = 52.03, d.f. = 2; two-sided p < 0.001. 
# The following two are also equivalent:
sct <- test_parameter(ans, method="score",
                tested=c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE))
sct <- test_parameter(ans, method="score", tested=6)
print(sct)
#> Tested effects:
#>  outdegree - activity 
#> chi-squared = 12.22, d.f. = 1; two-sided p < 0.001. 
test_parameter(ans, method="score", tested=TRUE)
#> Tested effects:
#>  outdegree - popularity(1) 
#>  outdegree - activity 
#> chi-squared = 14.16, d.f. = 2; two-sided p < 0.001. 
# Getting all 1-df score tests separately:
for (i in which(ans$test)){
   sct <- test_parameter(ans, method="score", tested=i)
   print(sct)}
#> Tested effects:
#>  outdegree - popularity(1) 
#> chi-squared = 9.53, d.f. = 1; two-sided p = 0.002. 
#> Tested effects:
#>  outdegree - activity 
#> chi-squared = 12.22, d.f. = 1; two-sided p < 0.001. 
# Testing that endowment and creation effects are identical:
myeff1 <- make_specification(mydata)
myeff1 <- set_effect(myeff1, transTrip)
#>   effectNumber effectName          shortName include fix   test  initialValue
#> 1 20           transitive triplets transTrip TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
myeff1 <- set_effect(myeff1, recip, include=FALSE)
#>   effectNumber effectName  shortName include fix   test  initialValue parm
#> 1 14           reciprocity recip     FALSE   FALSE FALSE          0   0   
myeff1 <- set_effect(myeff1, recip, type='creation')
#>   effectNumber effectName  shortName include fix   test  initialValue parm
#> 1 16           reciprocity recip     TRUE    FALSE FALSE          0   0   
#>   type    
#> 1 creation
(myeff1 <- set_effect(myeff1, recip, type='endow'))
#>   effectNumber effectName  shortName include fix   test  initialValue parm
#> 1 15           reciprocity recip     TRUE    FALSE FALSE          0   0   
#>   type 
#> 1 endow
#>   effectName                 include fix   test  initialValue parm type    
#> 1 basic rate parameter mynet TRUE    FALSE FALSE    4.69604   0    rate    
#> 2 outdegree (density)        TRUE    FALSE FALSE   -1.48852   0    eval    
#> 3 reciprocity                TRUE    FALSE FALSE    0.00000   0    endow   
#> 4 reciprocity                TRUE    FALSE FALSE    0.00000   0    creation
#> 5 transitive triplets        TRUE    FALSE FALSE    0.00000   0    eval    
(ans1 <- siena(mydata, effects=myeff1, control_algo=myalgo, batch=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                Estimate   Standard   Convergence 
#>                                             Error      t-ratio   
#> 
#> Rate parameters: 
#>   0        Rate parameter       4.8542  ( 0.6652   )             
#> 
#> Other parameters: 
#>   1. eval  outdegree (density) -2.3566  ( 0.1376   )    0.2127   
#>   2. endow reciprocity          0.6121  ( 1.0170   )   -0.2976   
#>   3. creat reciprocity          3.3292  ( 0.4581   )    0.2552   
#>   4. eval  transitive triplets  0.5741  ( 0.1685   )    0.2552   
#> 
#> Overall maximum convergence ratio:    1.0880 
#> 
#> 
#> Total of 117 iteration steps.
#> 
test_parameter(ans1, method="same", tested=2, tested2=3)
#> Tested effects:
#>  reciprocity endow  ==  reciprocity creation 
#> chi-squared = 8.43, d.f. = 1; standard error = 0.936; one-sided Z = -2.90; two-sided p = 0.004. 
```
