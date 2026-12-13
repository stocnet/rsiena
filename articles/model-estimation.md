# Specifying and estimating a model

This article continues from [Getting
started](https://stocnet.github.io/rsiena/articles/getting-started.md).

## Data and a first model

We use the `s50` data again, with friendship as the dependent network,
smoking at wave 1 as a constant covariate, and alcohol use as a changing
covariate.

``` r

library(RSiena)
friendship <- as_dependent_rsiena(array(c(s501, s502, s503),
                                        dim = c(50, 50, 3)))
smoke1  <- as_covariate_rsiena(s50s[, 1])
alcohol <- as_covariate_rsiena(s50a)
mydata  <- make_data_rsiena(friendship, smoke1, alcohol)
```

The first model has transitivity, outdegree activity, indegree
popularity, three effects of alcohol, and smoking similarity:

``` r

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, list(transTrip, outAct, inPop), verbose = FALSE)
myeff <- set_effect(myeff, list(egoX, altX, simX), covar1 = "alcohol",
                    verbose = FALSE)
myeff <- set_effect(myeff, simX, covar1 = "smoke1", verbose = FALSE)
myalgo <- set_algorithm_saom(seed = 1293)
ans <- siena(mydata, effects = myeff, control_algo = myalgo)
#> tcltk DLL is linked to '/opt/X11/lib/libX11.6.dylib'
#> Package tcltk not available, forcing use of batch mode
ans
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                    Estimate   Standard   Convergence 
#>                                                 Error      t-ratio   
#> 
#> Rate parameters: 
#>   0.1      Rate parameter period 1  7.3883  ( 1.3901   )             
#>   0.2      Rate parameter period 2  5.6246  ( 1.0393   )             
#> 
#> Other parameters: 
#>   1.  eval outdegree (density)     -1.6077  ( 0.3032   )    0.0215   
#>   2.  eval reciprocity              2.2354  ( 0.1983   )    0.0473   
#>   3.  eval transitive triplets      0.7858  ( 0.0827   )    0.0379   
#>   4.  eval indegree - popularity   -0.1215  ( 0.0667   )   -0.0172   
#>   5.  eval outdegree - activity    -0.1533  ( 0.0488   )    0.0227   
#>   6.  eval smoke1 similarity        0.2507  ( 0.2043   )    0.0321   
#>   7.  eval alcohol alter           -0.0160  ( 0.0741   )   -0.0325   
#>   8.  eval alcohol ego              0.0995  ( 0.0850   )    0.0425   
#>   9.  eval alcohol similarity       0.5692  ( 0.3032   )    0.0286   
#> 
#> Overall maximum convergence ratio:    0.2118 
#> 
#> 
#> Total of 2433 iteration steps.
```

## Reading the results

The **convergence t-ratio** in the last column checks the convergence of
the algorithm; it is not a test of the effect. All convergence t-ratios
should be less than 0.1 in absolute value, and the overall maximum
convergence ratio should be less than 0.25 (see Section 7.3 of the
manual).

The results object holds, among other things, the estimates, their
standard errors, and their covariance matrix:

``` r

ans$theta
#>         coef 
#>  [1,] -1.6077
#>  [2,]  2.2354
#>  [3,]  0.7858
#>  [4,] -0.1215
#>  [5,] -0.1533
#>  [6,]  0.2507
#>  [7,] -0.0160
#>  [8,]  0.0995
#>  [9,]  0.5692
ans$se
#> [1] 0.30316205 0.19826265 0.08273590 0.06673841 0.04875751 0.20433837 0.07413760
#> [8] 0.08504161 0.30323530
```

`summary(ans)` gives a longer summary. To make a table for a paper, use
`siena_table(ans, type = "html")` (or `type = "tex"`), which writes a
file to the working directory.

The estimation simulates the network evolution, so two runs give
slightly different results. For results that you report, set `n3` (the
number of iterations in phase 3) in
[`set_algorithm_saom()`](https://stocnet.github.io/rsiena/reference/set_algorithm_saom.md)
to a larger value than the default 1000, for example `n3 = 5000`, and
set `seed` for reproducible results.

## Choosing the effects of an actor variable

How can you choose the effects of an actor variable such as alcohol use?
Snijders and Lomi (2019) propose to start from five effects, and to
interpret them together with a *selection table*.

> Snijders, T.A.B. and Lomi, A. (2019). Beyond homophily: Incorporating
> actor variables in statistical network models. *Network Science*, 7,
> 1–19. <https://doi.org/10.1017/nws.2018.30>

``` r

myeff2 <- make_specification(mydata)
myeff2 <- set_effect(myeff2, list(transTrip, outAct), verbose = FALSE)
myeff2 <- set_effect(myeff2, list(egoX, altX, egoSqX, egoXaltX, diffSqX),
                     covar1 = "alcohol", verbose = FALSE)
myeff2 <- set_effect(myeff2, simX, covar1 = "smoke1", verbose = FALSE)
ans2 <- siena(mydata, effects = myeff2, control_algo = myalgo)
#> tcltk DLL is linked to '/opt/X11/lib/libX11.6.dylib'
#> Package tcltk not available, forcing use of batch mode
ans2
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                        Estimate   Standard   Convergence 
#>                                                     Error      t-ratio   
#> 
#> Rate parameters: 
#>   0.1      Rate parameter period 1      7.3610  ( 1.3540   )             
#>   0.2      Rate parameter period 2      5.6766  ( 1.0018   )             
#> 
#> Other parameters: 
#>    1. eval outdegree (density)         -1.9271  ( 0.2637   )   -0.0246   
#>    2. eval reciprocity                  2.4107  ( 0.2209   )    0.0200   
#>    3. eval transitive triplets          0.7367  ( 0.0818   )    0.0385   
#>    4. eval outdegree - activity        -0.1843  ( 0.0532   )   -0.0125   
#>    5. eval smoke1 similarity            0.2801  ( 0.2123   )    0.0912   
#>    6. eval alcohol alter               -0.0315  ( 0.0739   )   -0.0057   
#>    7. eval alcohol ego                  0.0803  ( 0.0884   )   -0.0364   
#>    8. eval alcohol squared ego          0.2355  ( 0.0939   )   -0.0407   
#>    9. eval alcohol diff. squared       -0.1030  ( 0.0626   )   -0.0662   
#>   10. eval alcohol ego x alcohol alter -0.0928  ( 0.1207   )    0.0116   
#> 
#> Overall maximum convergence ratio:    0.1756 
#> 
#> 
#> Total of 2726 iteration steps.
```

It is almost impossible to interpret five parameters one by one. The
selection table gives, for each combination of the alcohol use of ego
(rows) and alter (columns), the total contribution of the five alcohol
effects to the evaluation function:

``` r

(table.alcohol <- interpret_selection(ans2, mydata, "friendship", "alcohol"))
#> Dependent network friendship ; actor variable alcohol .
#> Parameters found are
#>        altX        egoX      egoSqX    egoXaltX     diffSqX 
#> -0.03148329  0.08025448  0.23552676 -0.09277987 -0.10298243 
#> Check that these parameter values are correct!
#> The subtracted mean value of alcohol is 2.99 .
#>             1           2            3             4           5
#> 1  0.46823730  0.51840352 0.3626048755  0.0008413622 -0.56688702
#> 2 -0.07172847  0.09162275 0.0490091003 -0.1995694179 -0.65411280
#> 3 -0.34660557 -0.07006936 0.0005019866 -0.1348915365 -0.47624993
#> 4 -0.35639401  0.03332719 0.2170835344  0.1948750065 -0.03329839
#> 5 -0.10109379  0.40181241 0.6987537437  0.7897302109  0.67474181
```

The [autograph](https://stocnet.github.io/autograph/) package plots it.
There is one curve for each value of ego’s alcohol use; the horizontal
axis gives alter’s alcohol use.

``` r

library(autograph)
plot(table.alcohol)
```

![](model-estimation_files/figure-html/selplot-1.png)

If the top of each curve is near ego’s own value, this shows homophily.
Differences in the height of the curves show how the tendency to have
friends depends on ego’s alcohol use.

### Backward selection

The model can then be made simpler, one effect at a time. Remove the
effect with the smallest absolute t-statistic, but keep the lower-order
effects of an interaction that stays in the model. Here we remove
`altX`, and then `egoXaltX`:

``` r

myeff3 <- set_effect(myeff2, altX, covar1 = "alcohol",
                     include = FALSE, verbose = FALSE)
ans3 <- siena(mydata, effects = myeff3, control_algo = myalgo)
#> tcltk DLL is linked to '/opt/X11/lib/libX11.6.dylib'
#> Package tcltk not available, forcing use of batch mode
ans3
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                        Estimate   Standard   Convergence 
#>                                                     Error      t-ratio   
#> 
#> Rate parameters: 
#>   0.1      Rate parameter period 1      7.2758  ( 1.3490   )             
#>   0.2      Rate parameter period 2      5.6049  ( 0.9848   )             
#> 
#> Other parameters: 
#>   1.  eval outdegree (density)         -1.9109  ( 0.2525   )   -0.0909   
#>   2.  eval reciprocity                  2.3958  ( 0.2015   )   -0.0524   
#>   3.  eval transitive triplets          0.7353  ( 0.0841   )   -0.0793   
#>   4.  eval outdegree - activity        -0.1867  ( 0.0530   )   -0.1009   
#>   5.  eval smoke1 similarity            0.2982  ( 0.2146   )   -0.0205   
#>   6.  eval alcohol ego                  0.0637  ( 0.0813   )    0.0522   
#>   7.  eval alcohol squared ego          0.2299  ( 0.0988   )   -0.0862   
#>   8.  eval alcohol diff. squared       -0.1003  ( 0.0611   )   -0.0487   
#>   9.  eval alcohol ego x alcohol alter -0.0891  ( 0.1165   )   -0.0419   
#> 
#> Overall maximum convergence ratio:    0.1596 
#> 
#> 
#> Total of 2529 iteration steps.
myeff4 <- set_effect(myeff3, egoXaltX, covar1 = "alcohol",
                     include = FALSE, verbose = FALSE)
ans4 <- siena(mydata, effects = myeff4, control_algo = myalgo)
#> tcltk DLL is linked to '/opt/X11/lib/libX11.6.dylib'
#> Package tcltk not available, forcing use of batch mode
ans4
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                    Estimate   Standard   Convergence 
#>                                                 Error      t-ratio   
#> 
#> Rate parameters: 
#>   0.1      Rate parameter period 1  7.3173  ( 1.3414   )             
#>   0.2      Rate parameter period 2  5.5679  ( 0.9907   )             
#> 
#> Other parameters: 
#>   1.  eval outdegree (density)     -1.9556  ( 0.2540   )   -0.0872   
#>   2.  eval reciprocity              2.3687  ( 0.2021   )   -0.0704   
#>   3.  eval transitive triplets      0.7211  ( 0.0781   )   -0.0893   
#>   4.  eval outdegree - activity    -0.1768  ( 0.0534   )   -0.0738   
#>   5.  eval smoke1 similarity        0.3046  ( 0.1990   )   -0.0115   
#>   6.  eval alcohol ego              0.0610  ( 0.0847   )    0.1198   
#>   7.  eval alcohol squared ego      0.1584  ( 0.0674   )   -0.1004   
#>   8.  eval alcohol diff. squared   -0.0561  ( 0.0260   )   -0.0077   
#> 
#> Overall maximum convergence ratio:    0.2362 
#> 
#> 
#> Total of 2445 iteration steps.
```

g.width = 7, fig.height = 4.5} plot(interpret_selection(ans3, mydata,
“friendship”, “alcohol”))


    Section 14.3 of the manual explains selection tables in more detail.

    ## Better convergence

    If the convergence is not good enough,
    continue from the previous results with `prevAns`.
    The estimates in the previous results are then the starting values,
    and phase 1 of the algorithm is skipped.
    You can use `prevAns` if the specification is the same,
    or if effects were only added.
    If effects were dropped, start again without `prevAns`
    (or use `update_theta()` to set the starting values).

    For precise final results, continue with a long phase 2 subphase
    and a long phase 3:


    ``` r
    algo1 <- set_algorithm_saom(nsub = 1, n2start = 2000, n3 = 5000, seed = 99)
    ans5 <- siena(mydata, effects = myeff, control_algo = algo1,
                 prevAns = ans4)
    #> tcltk DLL is linked to '/opt/X11/lib/libX11.6.dylib'
    #> Package tcltk not available, forcing use of batch mode
    ans5$tconv.max
    #>            [,1]
    #> [1,] 0.03907298

Chapter 7 of the manual gives more advice about convergence and the
settings of the algorithm.

## Testing effects

RSiena has three types of test.

### t-type tests of one parameter

Divide the estimate by its standard error.
[`test_parameter()`](https://stocnet.github.io/rsiena/reference/test_parameter.md)
gives the test. For alcohol similarity:

``` r

(alcsim <- which(ans5$effects$shortName == "simX" &
                ans5$effects$interaction1 == "alcohol"))
#> [1] 9
test_parameter(ans5, tested = alcsim)
#> Tested effects:
#>  alcohol similarity 
#> chi-squared = 3.51, d.f. = 1; standard error = 0.305; one-sided Z = 1.87; two-sided p = 0.061.
```

A one-sided test is appropriate when the direction of the effect was
expected in advance; then divide the two-sided p-value by 2.

### Tests of several parameters

[`test_parameter()`](https://stocnet.github.io/rsiena/reference/test_parameter.md)
with several parameters gives a joint Wald-type test. Compare the three
alcohol effects in the first model with the three alcohol effects in the
model from the backward selection:

``` r

(alc  <- which(ans5$effects$interaction1 == "alcohol"))
#> [1] 7 8 9
(alc3 <- which(ans5$effects$interaction1 == "alcohol"))
#> [1] 7 8 9
test_parameter(ans5, tested = alc)
#> Tested effects:
#>  alcohol alter 
#>  alcohol ego 
#>  alcohol similarity 
#> chi-squared = 4.83, d.f. = 3; two-sided p = 0.185.
test_parameter(ans5, tested = alc3)
#> Tested effects:
#>  alcohol alter 
#>  alcohol ego 
#>  alcohol similarity 
#> chi-squared = 4.83, d.f. = 3; two-sided p = 0.185.
```

### Score-type tests

A score-type test tests an effect without estimating it. Include the
effect, fix it at 0, and mark it to be tested. Here we test the effect
of indegree popularity:

``` r

myeff <- set_effect(myeff, inPop, fix = TRUE, test = TRUE, verbose = FALSE)
ans6 <- siena(mydata, effects = myeff, control_algo = myalgo)
#> tcltk DLL is linked to '/opt/X11/lib/libX11.6.dylib'
#> Package tcltk not available, forcing use of batch mode
(inpop <- which(ans6$effects$shortName == "inPop"))
#> [1] 4
test_parameter(ans6, tested = inpop, method = "score")
#> Tested effects:
#>  indegree - popularity 
#> chi-squared = 2.99, d.f. = 1; two-sided p = 0.084.
```

See
[`?test_parameter`](https://stocnet.github.io/rsiena/reference/test_parameter.md)
for more options.

## Time heterogeneity

Are the parameters the same in the two periods?
[`test_time()`](https://stocnet.github.io/rsiena/reference/test_time.md)
applies a score test for each effect and each period.

``` r

tt <- test_time(ans)
summary(tt)
#> Joint significance test of time heterogeneity:
#> chi-squared =   9.20, d.f. = 9, p= 0.4194, 
#> where H0: The following parameters are zero:
#>  (1) (*)Dummy2:outdegree (density)
#>  (2) (*)Dummy2:reciprocity
#>  (3) (*)Dummy2:transitive triplets
#>  (4) (*)Dummy2:indegree - popularity
#>  (5) (*)Dummy2:outdegree - activity
#>  (6) (*)Dummy2:smoke1 similarity
#>  (7) (*)Dummy2:alcohol alter
#>  (8) (*)Dummy2:alcohol ego
#>  (9) (*)Dummy2:alcohol similarity
#> 
#> Individual significance tests and one-step estimators:
#>                                 Initial Est. One Step Est. p-Value
#> outdegree (density)             -1.6077      -1.5535        0.0000
#> reciprocity                      2.2354       1.8761        0.0000
#> transitive triplets              0.7858       0.7465        0.0000
#> indegree - popularity           -0.1215      -0.0395        0.0690
#> outdegree - activity            -0.1533      -0.1832        0.0020
#> smoke1 similarity                0.2507       0.3030        0.2200
#> alcohol alter                   -0.0160      -0.1295        0.8290
#> alcohol ego                      0.0995       0.0793        0.2420
#> alcohol similarity               0.5692       0.7541        0.0600
#> (*)Dummy2:outdegree (density)    0.0000      -0.0667        0.8250
#> (*)Dummy2:reciprocity            0.0000       0.6515        0.2990
#> (*)Dummy2:transitive triplets    0.0000       0.0796        0.5090
#> (*)Dummy2:indegree - popularity  0.0000      -0.1455        0.9650
#> (*)Dummy2:outdegree - activity   0.0000       0.0378        0.6770
#> (*)Dummy2:smoke1 similarity      0.0000      -0.2633        0.1510
#> (*)Dummy2:alcohol alter          0.0000       0.1999        0.0660
#> (*)Dummy2:alcohol ego            0.0000       0.0580        0.1440
#> (*)Dummy2:alcohol similarity     0.0000      -0.3147        0.6970
#> 
#> Effect-wise joint significance tests
#> (i.e. each effect across all dummies):
#>                       chi-sq. df p-value
#> outdegree (density)      0.05  1   0.823
#> reciprocity              1.08  1   0.299
#> transitive triplets      0.44  1   0.507
#> indegree - popularity    0.00  1   1.000
#> outdegree - activity     0.17  1   0.680
#> smoke1 similarity        2.06  1   0.151
#> alcohol alter            3.38  1   0.066
#> alcohol ego              2.14  1   0.144
#> alcohol similarity       0.15  1   0.699
#> 
#> Period-wise joint significance tests
#> (i.e. each period across all parameters):
#>          chi-sq. df p-value
#> Period 1     9.2  9   0.419
#> Period 2     9.2  9   0.419
#> 
#> Use the following indices for plotting:
#>   (1) outdegree (density)
#>   (2) reciprocity
#>   (3) transitive triplets
#>   (4) indegree - popularity
#>   (5) outdegree - activity
#>   (6) smoke1 similarity
#>   (7) alcohol alter
#>   (8) alcohol ego
#>   (9) alcohol similarity
#> 
#> If you would like to fit time dummies to your model,
#> use the includeTimeDummy function.
#> Type "?test_time" for more information on this output.
```

If the overall test is significant, the effect-wise and period-wise
results show where the heterogeneity is.
[`includeTimeDummy()`](https://stocnet.github.io/rsiena/reference/includeTimeDummy.md)
then adds parameters for the separate periods.

## Literature

> Tom A.B. Snijders and Christian Steglich (2027).  
> Stochastic Actor-Oriented Models for Longitudinal Networks  
> *Cambridge University Press*  
> Estimation and testing is treated in Chapter 5; time homogeneity
> testing in Section 9.2.

## Summary of the code

``` r

library(RSiena)
friendship <- as_dependent_rsiena(array(c(s501, s502, s503),
                                        dim = c(50, 50, 3)))
smoke1  <- as_covariate_rsiena(s50s[, 1])
alcohol <- as_covariate_rsiena(s50a)
mydata  <- make_data_rsiena(friendship, smoke1, alcohol)
write_report(mydata)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, list(transTrip, outAct))
myeff <- set_effect(myeff, list(egoX, altX, simX), covar1 = "alcohol")
myeff <- set_effect(myeff, simX, covar1 = "smoke1")
ans <- siena(mydata, effects = myeff, batch = TRUE)
ans
```
