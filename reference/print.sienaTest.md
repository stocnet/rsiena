# Print method for Wald and score tests for RSiena results

This method prints Wald-type and score-type tests for results estimated
by [`siena`](https://stocnet.github.io/rsiena/reference/siena.md).

## Usage

``` r
# S3 method for class 'sienaTest'
print(x, ...)
```

## Arguments

- x:

  An object of type `sienaTest`, produced by
  [`test_parameter`](https://stocnet.github.io/rsiena/reference/test_parameter.md).

- ...:

  Extra arguments (not used at present).

## Details

The function
[`test_parameter`](https://stocnet.github.io/rsiena/reference/test_parameter.md)
produces an object of type
[`sienaTest`](https://stocnet.github.io/rsiena/reference/test_parameter.md).
These can be printed by this method.

## Value

An object of type
[`sienaTest`](https://stocnet.github.io/rsiena/reference/test_parameter.md).

## Author

Tom Snijders

## See also

[`siena`](https://stocnet.github.io/rsiena/reference/siena.md),
[`test_parameter`](https://stocnet.github.io/rsiena/reference/test_parameter.md).

## Examples

``` r
mynet <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mydata <- make_data_rsiena(mynet)
myeff <- make_specification(mydata)
myalgo <- set_algorithm_saom(nsub=2, n3=100, seed=1291)
# nsub=1, n3=40 is used here for having a brief computation, not for practice.
myeff <- set_effect(myeff, list(transTrip, gwespFF))
#>   effectNumber effectName            shortName include fix   test  initialValue
#> 1 20           transitive triplets   transTrip TRUE    FALSE FALSE          0  
#> 2 53           GWESP I -> K -> J (#) gwespFF   TRUE    FALSE FALSE          0  
#>   parm
#> 1  0  
#> 2 69  
myeff <- set_effect(myeff, list(outAct, inPop, inAct))
#>   effectNumber effectName             shortName include fix   test 
#> 1  77          indegree - popularity  inPop     TRUE    FALSE FALSE
#> 2 114          outdegree - activity   outAct    TRUE    FALSE FALSE
#> 3 123          indegree - activity(#) inAct     TRUE    FALSE FALSE
#>   initialValue parm
#> 1          0   0   
#> 2          0   0   
#> 3          0   1   
myeff <- set_effect(myeff, list(inInAss, outOutAss), fix=TRUE, test=TRUE)
#>   effectNumber effectName                         shortName include fix  test
#> 1 179          out-out degree^(1/#) assortativity outOutAss TRUE    TRUE TRUE
#> 2 188          in-in degree^(1/#) assortativity   inInAss   TRUE    TRUE TRUE
#>   initialValue parm
#> 1          0   2   
#> 2          0   2   
(ans <- siena(mydata, effects=myeff, control_algo=myalgo,
                                            silent=TRUE, batch=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                              Estimate   Standard   Convergence 
#>                                                           Error      t-ratio   
#> 
#> Rate parameters: 
#>   0       Rate parameter                      6.6523  ( 1.1670   )             
#> 
#> Other parameters: 
#>   1. eval outdegree (density)                -1.6423  ( 0.6121   )   -0.0511   
#>   2. eval reciprocity                         2.7609  ( 0.6801   )   -0.0547   
#>   3. eval transitive triplets                -0.5005  ( 1.2779   )   -0.1096   
#>   4. eval GWESP I -> K -> J (69)              3.1998  ( 2.5507   )   -0.0840   
#>   5. eval indegree - popularity              -0.1216  ( 0.0982   )   -0.1484   
#>   6. eval outdegree - activity               -0.1025  ( 0.0802   )   -0.0651   
#>   7. eval indegree - activity(1)             -0.2206  ( 0.1418   )   -0.0150   
#>   8. eval out-out degree^(1/2) assortativity  0.0000  (     NA   )   -0.0598   
#>   9. eval in-in degree^(1/2) assortativity    0.0000  (     NA   )    0.0028   
#> 
#> Overall maximum convergence ratio:    0.7209 
#> 
#> 
#> Score test for 2 parameters:
#> chi-squared = 0.89, p = 0.6399.
#> 
#> Total of 490 iteration steps.
#> 
test_parameter(ans, method="score", tested=ans$test)
#> Tested effects:
#>  out-out degree^(1/2) assortativity 
#>  in-in degree^(1/2) assortativity 
#> chi-squared = 0.89, d.f. = 2; two-sided p = 0.64. 
for (i in which(ans$test)){
   sct <- test_parameter(ans, method="score", tested=i)
   print(sct)}
#> Tested effects:
#>  out-out degree^(1/2) assortativity 
#> chi-squared = 0.10, d.f. = 1; two-sided p = 0.747. 
#> Tested effects:
#>  in-in degree^(1/2) assortativity 
#> chi-squared = 0.29, d.f. = 1; two-sided p = 0.588. 
test_parameter(ans, method="score", tested=TRUE, onestep=TRUE)
#> Tested effects:
#>  out-out degree^(1/2) assortativity 
#>  in-in degree^(1/2) assortativity 
#> chi-squared = 0.89, d.f. = 2; two-sided p = 0.64. 
#> One-step estimates:
#> outdegree (density)                 -4.803 
#> reciprocity                          4.345 
#> transitive triplets                 -2.966 
#> GWESP I -> K -> J (69)               7.812 
#> indegree - popularity                0.263 
#> outdegree - activity                -0.542 
#> indegree - activity(1)              -0.045 
#> out-out degree^(1/2) assortativity   2.060 
#> in-in degree^(1/2) assortativity    -1.595 
myeff1 <- set_effect(myeff, list(inInAss, outOutAss))
#>   effectNumber effectName                         shortName include fix   test 
#> 1 179          out-out degree^(1/#) assortativity outOutAss TRUE    FALSE FALSE
#> 2 188          in-in degree^(1/#) assortativity   inInAss   TRUE    FALSE FALSE
#>   initialValue parm
#> 1          0   2   
#> 2          0   2   
(ans1 <- siena(mydata, effects=myeff1, control_algo=myalgo,
                                   prevAns=ans, silent=TRUE, batch=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                              Estimate   Standard   Convergence 
#>                                                           Error      t-ratio   
#> 
#> Rate parameters: 
#>   0       Rate parameter                      6.0898  ( 0.9816   )             
#> 
#> Other parameters: 
#>   1. eval outdegree (density)                -1.9292  ( 1.7782   )   -0.0231   
#>   2. eval reciprocity                         3.0107  ( 1.1171   )   -0.0645   
#>   3. eval transitive triplets                -0.5279  ( 1.2200   )   -0.0777   
#>   4. eval GWESP I -> K -> J (69)              3.3610  ( 2.5268   )   -0.0549   
#>   5. eval indegree - popularity              -0.0418  ( 0.2697   )   -0.0220   
#>   6. eval outdegree - activity               -0.1462  ( 0.4094   )   -0.0446   
#>   7. eval indegree - activity(1)             -0.1963  ( 0.6050   )   -0.0541   
#>   8. eval out-out degree^(1/2) assortativity  0.2668  ( 1.3189   )   -0.0753   
#>   9. eval in-in degree^(1/2) assortativity   -0.3515  ( 1.4453   )   -0.0224   
#> 
#> Overall maximum convergence ratio:    0.7978 
#> 
#> 
#> Total of 490 iteration steps.
#> 
```
