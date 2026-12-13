# Co-evolution of networks and behavior

Do adolescents choose friends who drink like them (*selection*), or do
they start to drink like their friends (*influence*)? Both processes
make friends similar, so a cross-sectional analysis cannot separate
them. A SAOM with the network and the behaviour as dependent variables
can (Steglich, Snijders and Pearson, 2010).

This article is based on the scripts `Rscript04SienaBehaviour.R` by Tom
Snijders and `Lab_coevolution.R` by Christian Steglich and Tom Snijders.

> Steglich, C.E.G., Snijders, T.A.B. and Pearson, M. (2010). Dynamic
> networks and behavior: Separating selection from influence.
> *Sociological Methodology*, 40, 329–393.
> <https://doi.org/10.1111/j.1467-9531.2010.01225.x>

## Data

The `s50` data have friendship at three waves, and smoking and alcohol
use at the same three waves. Here, friendship, smoking and drinking are
all dependent variables.

``` r

library(RSiena)
friendship <- as_dependent_rsiena(array(c(s501, s502, s503),
                                        dim = c(50, 50, 3)))
drinking <- as_dependent_rsiena(s50a, type = "behavior")
smoking  <- as_dependent_rsiena(s50s, type = "behavior")
mydata <- make_data_rsiena(friendship, smoking, drinking)
mydata
#> Dependent variables:  friendship, smoking, drinking 
#> Number of observations: 3 
#> 
#> Nodeset                  Actors 
#> Number of nodes              50 
#> 
#> Dependent variable friendship      
#> Type               oneMode         
#> Observations       3               
#> Nodeset            Actors          
#> Densities          0.046 0.047 0.05
#> 
#> Dependent variable smoking 
#> Type               behavior
#> Observations       3       
#> Nodeset            Actors  
#> Range              1 - 3   
#> 
#> Dependent variable drinking
#> Type               behavior
#> Observations       3       
#> Nodeset            Actors  
#> Range              1 - 5
```

`write_report(mydata)` writes descriptive statistics to a file. For
behaviour variables, it also gives the number of increases and decreases
between waves. Moran’s I and related measures (for example, `nacf()` in
the sna package) describe how similar friends are.

## Specification

The model has three parts, one for each dependent variable. First the
structural effects for friendship:

``` r

myeff <- make_specification(mydata)
myeff <- set_effect(myeff, list(outAct, inPop, transTrip, transRecTrip),
                    verbose = FALSE)
```

Then the **selection** effects: how smoking and drinking affect the
choice of friends.

``` r

myeff <- set_effect(myeff, simX, covar1 = "smoking", verbose = FALSE)
myeff <- set_effect(myeff, list(egoX, altX, egoXaltX, egoSqX),
                    covar1 = "drinking", verbose = FALSE)
```

Then the **influence** effects: how friends affect smoking and drinking.
These effects belong to the behaviour variables, so `depvar` must name
the behaviour variable.

``` r

myeff <- set_effect(myeff, avAlt, depvar = "drinking",
                    covar1 = "friendship", verbose = FALSE)
myeff <- set_effect(myeff, avSim, depvar = "smoking",
                    covar1 = "friendship", verbose = FALSE)
myeff
#>    name       effectName                          include fix   test 
#> 1  friendship constant friendship rate (period 1) TRUE    FALSE FALSE
#> 2  friendship constant friendship rate (period 2) TRUE    FALSE FALSE
#> 3  friendship outdegree (density)                 TRUE    FALSE FALSE
#> 4  friendship reciprocity                         TRUE    FALSE FALSE
#> 5  friendship transitive triplets                 TRUE    FALSE FALSE
#> 6  friendship transitive recipr. triplets         TRUE    FALSE FALSE
#> 7  friendship indegree - popularity               TRUE    FALSE FALSE
#> 8  friendship outdegree - activity                TRUE    FALSE FALSE
#> 9  friendship smoking similarity                  TRUE    FALSE FALSE
#> 10 friendship drinking alter                      TRUE    FALSE FALSE
#> 11 friendship drinking ego                        TRUE    FALSE FALSE
#> 12 friendship drinking squared ego                TRUE    FALSE FALSE
#> 13 friendship drinking ego x drinking alter       TRUE    FALSE FALSE
#> 14 smoking    rate smoking (period 1)             TRUE    FALSE FALSE
#> 15 smoking    rate smoking (period 2)             TRUE    FALSE FALSE
#> 16 smoking    smoking linear shape                TRUE    FALSE FALSE
#> 17 smoking    smoking quadratic shape             TRUE    FALSE FALSE
#> 18 smoking    smoking average similarity          TRUE    FALSE FALSE
#> 19 drinking   rate drinking (period 1)            TRUE    FALSE FALSE
#> 20 drinking   rate drinking (period 2)            TRUE    FALSE FALSE
#> 21 drinking   drinking linear shape               TRUE    FALSE FALSE
#> 22 drinking   drinking quadratic shape            TRUE    FALSE FALSE
#> 23 drinking   drinking average alter              TRUE    FALSE FALSE
#>    initialValue parm
#> 1     4.69604   0   
#> 2     4.32885   0   
#> 3    -1.46770   0   
#> 4     0.00000   0   
#> 5     0.00000   0   
#> 6     0.00000   0   
#> 7     0.00000   0   
#> 8     0.00000   0   
#> 9     0.00000   0   
#> 10    0.00000   0   
#> 11    0.00000   0   
#> 12    0.00000   0   
#> 13    0.00000   0   
#> 14    0.81720   0   
#> 15    0.43579   0   
#> 16   -0.22314   0   
#> 17    0.00000   0   
#> 18    0.00000   0   
#> 19    0.70571   0   
#> 20    0.84939   0   
#> 21    0.32237   0   
#> 22    0.00000   0   
#> 23    0.00000   0
```

The effects `egoXaltX` (selection) and `avAlt` (influence) for drinking
are a matching pair, as are `simX` and `avSim` for smoking. Use such
pairs, so that selection and influence are measured in the same terms.

## Estimation

``` r

algo <- set_algorithm_saom(seed = 1410)
ans <- siena(mydata, effects = myeff, control_algo = algo, batch = TRUE)
ans
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                                Estimate   Standard   Convergence 
#>                                                             Error      t-ratio   
#> Network Dynamics 
#>    1. rate constant friendship rate (period 1)  6.7216  ( 1.1160   )   -0.0244   
#>    2. rate constant friendship rate (period 2)  5.3239  ( 1.0725   )    0.0522   
#>    3. eval outdegree (density)                 -1.8145  ( 0.3339   )    0.0190   
#>    4. eval reciprocity                          2.6007  ( 0.2772   )    0.0217   
#>    5. eval transitive triplets                  1.1358  ( 0.1602   )    0.0431   
#>    6. eval transitive recipr. triplets         -0.6510  ( 0.2359   )    0.0463   
#>    7. eval indegree - popularity               -0.1301  ( 0.0667   )    0.0343   
#>    8. eval outdegree - activity                -0.1936  ( 0.0636   )    0.0256   
#>    9. eval smoking similarity                   0.7221  ( 0.4104   )    0.0897   
#>   10. eval drinking alter                      -0.0295  ( 0.0976   )   -0.0821   
#>   11. eval drinking ego                         0.1259  ( 0.1327   )   -0.0228   
#>   12. eval drinking squared ego                 0.1924  ( 0.1265   )    0.0483   
#>   13. eval drinking ego x drinking alter        0.0771  ( 0.0763   )    0.0597   
#> 
#> Behavior Dynamics
#>   14. rate <1> rate smoking (period 1)          3.2353  ( 1.4153   )   -0.0293   
#>   15. rate <1> rate smoking (period 2)          2.8557  ( 1.1183   )   -0.0040   
#>   16. eval <1> smoking linear shape            -1.3277  ( 0.4092   )    0.0168   
#>   17. eval <1> smoking quadratic shape          1.9460  ( 0.3955   )   -0.0154   
#>   18. eval <1> smoking average similarity       2.7511  ( 1.2322   )   -0.0042   
#>   19. rate <2> rate drinking (period 1)         1.3257  ( 0.3969   )    0.0582   
#>   20. rate <2> rate drinking (period 2)         1.7651  ( 0.4624   )   -0.0328   
#>   21. eval <2> drinking linear shape            0.4086  ( 0.2216   )    0.0306   
#>   22. eval <2> drinking quadratic shape        -0.5269  ( 0.2818   )   -0.0318   
#>   23. eval <2> drinking average alter           1.0982  ( 0.6687   )   -0.0320   
#> 
#> Overall maximum convergence ratio:    0.2205 
#> 
#> 
#> Total of 3815 iteration steps.
```

Continue the estimation for better convergence and precise standard
errors (see Section 7.3.3 of the manual):

``` r

algo2 <- set_algorithm_saom(seed = 828, n3 = 5000, nsub = 1,
                            n2start = 2000, firstg = 0.01)
ans2 <- siena(mydata, effects = myeff, control_algo = algo2,
              prevAns = ans, batch = TRUE)
ans2
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                                Estimate   Standard   Convergence 
#>                                                             Error      t-ratio   
#> Network Dynamics 
#>    1. rate constant friendship rate (period 1)  6.7302  ( 1.2486   )   -0.0296   
#>    2. rate constant friendship rate (period 2)  5.3137  ( 0.9386   )    0.0446   
#>    3. eval outdegree (density)                 -1.8142  ( 0.3383   )    0.0128   
#>    4. eval reciprocity                          2.6082  ( 0.2622   )   -0.0040   
#>    5. eval transitive triplets                  1.1476  ( 0.1584   )    0.0213   
#>    6. eval transitive recipr. triplets         -0.6688  ( 0.2279   )    0.0015   
#>    7. eval indegree - popularity               -0.1322  ( 0.0673   )    0.0134   
#>    8. eval outdegree - activity                -0.1921  ( 0.0629   )    0.0164   
#>    9. eval smoking similarity                   0.7102  ( 0.4241   )    0.0200   
#>   10. eval drinking alter                      -0.0265  ( 0.1018   )   -0.0199   
#>   11. eval drinking ego                         0.1260  ( 0.1253   )    0.0048   
#>   12. eval drinking squared ego                 0.1886  ( 0.1501   )   -0.0006   
#>   13. eval drinking ego x drinking alter        0.0757  ( 0.0845   )    0.0313   
#> 
#> Behavior Dynamics
#>   14. rate <1> rate smoking (period 1)          3.2548  ( 1.6957   )   -0.0024   
#>   15. rate <1> rate smoking (period 2)          2.8234  ( 1.4744   )   -0.0184   
#>   16. eval <1> smoking linear shape            -1.3271  ( 0.4283   )    0.0224   
#>   17. eval <1> smoking quadratic shape          1.9586  ( 0.3860   )    0.0074   
#>   18. eval <1> smoking average similarity       2.7976  ( 1.2553   )    0.0295   
#>   19. rate <2> rate drinking (period 1)         1.3287  ( 0.3588   )    0.0023   
#>   20. rate <2> rate drinking (period 2)         1.7644  ( 0.4520   )    0.0043   
#>   21. eval <2> drinking linear shape            0.4059  ( 0.2183   )   -0.0287   
#>   22. eval <2> drinking quadratic shape        -0.5248  ( 0.2992   )    0.0064   
#>   23. eval <2> drinking average alter           1.0921  ( 0.7170   )   -0.0043   
#> 
#> Overall maximum convergence ratio:    0.1484 
#> 
#> 
#> Total of 7200 iteration steps.
```

The influence effect for drinking (`drinking average alter`) and the
selection effect (`drinking ego x drinking alter`) are estimated
together, each controlled for the other.

## Interpreting influence

As for selection, the parameters of a behaviour variable are easier to
read in a table or a plot. The *influence table* gives the evaluation
function of the behaviour for each value of ego’s behaviour (horizontal
axis) and each average value of the friends’ behaviour (one curve each):

``` r

library(autograph)
(influence.drinking <- interpret_influence(ans2, mydata,
                                           "friendship", "drinking"))
#> Network friendship ; dependent behavior drinking .
#> Parameters found are
#>  linear    quad   avAlt 
#>  0.4059 -0.5248  1.0921 
#> Levels of alter refer to average values of alter's behavior.
#>           1          2           3          4         5
#> 1  1.675904  1.4671563  0.20882752 -2.0990827 -5.456574
#> 2 -0.632056  0.2512911  0.08505682 -1.1307590 -3.396156
#> 3 -2.940016 -0.9645740 -0.03871388 -0.1624353 -1.335738
#> 4 -5.247975 -2.1804391 -0.16248458  0.8058885  0.724680
#> 5 -7.555935 -3.3963042 -0.28625528  1.7742122  2.785098
plot(influence.drinking)
```

![](coevolution_files/figure-html/inftable-1.png)

In a ministep, a pupil is more likely to change the behaviour towards a
higher value of this function. When the friends’ average is low, the
curves show pressure downwards; when it is high, pressure upwards.

For smoking, the influence effect is average similarity. Each curve
shows the hypothetical case that *all* friends have the same value, so
real cases are less extreme:

``` r

plot(interpret_influence(ans2, mydata, "friendship", "smoking"))
#> Network friendship ; dependent behavior smoking .
#> Parameters found are
#>  linear    quad   avSim 
#> -1.3271  1.9586  2.7976 
#> Levels of alter refer to constant values of alter's behavior.
```

![](coevolution_files/figure-html/inftable2-1.png)

Section 14.4 of the manual explains influence tables.

## Goodness of fit

Does the model reproduce features of the data that it does not model
directly? Simulate from the fitted model with `returnDeps = TRUE`. No
further estimation is needed, so set `nsub = 0`:

``` r

algo3 <- set_algorithm_saom(seed = 766, nsub = 0)
ans.gof <- siena(mydata, effects = myeff, control_algo = algo3,
                 prevAns = ans2, returnDeps = TRUE, batch = TRUE)
```

First, is there time heterogeneity?

``` r

test_time(ans.gof)
#> Joint significance test of time heterogeneity:
#> chi-squared =  16.03, d.f. = 17, p= 0.5220, 
#> where H0: The following parameters are zero:
#>  ( 1) (*)Dummy2:outdegree (density)
#>  ( 2) (*)Dummy2:reciprocity
#>  ( 3) (*)Dummy2:transitive triplets
#>  ( 4) (*)Dummy2:transitive recipr. triplets
#>  ( 5) (*)Dummy2:indegree - popularity
#>  ( 6) (*)Dummy2:outdegree - activity
#>  ( 7) (*)Dummy2:smoking similarity
#>  ( 8) (*)Dummy2:drinking alter
#>  ( 9) (*)Dummy2:drinking ego
#>  (10) (*)Dummy2:drinking squared ego
#>  (11) (*)Dummy2:drinking ego x drinking alter
#>  (12) (*)Dummy2:smoking linear shape
#>  (13) (*)Dummy2:smoking quadratic shape
#>  (14) (*)Dummy2:smoking average similarity
#>  (15) (*)Dummy2:drinking linear shape
#>  (16) (*)Dummy2:drinking quadratic shape
#>  (17) (*)Dummy2:drinking average alter
```

Then compare statistics of the observed data with the same statistics of
the simulated data. A small p-value shows a poor fit.

``` r

gof.out <- test_gof(ans.gof, OutdegreeDistribution, varName = "friendship",
                    cumulative = FALSE, levls = 0:10)
gof.out
#> Siena Goodness of Fit ( OutdegreeDistribution ), all periods
#> =====
#> Monte Carlo Mahalanobis distance test p-value:  0.877 
#> **Note: Only 10 statistics are necessary in the auxiliary function.
#> -----
#> One tailed test used  (i.e. estimated probability of greater distance than observation).
#> -----
#> Calculated joint MHD = ( 9.63 ) for current model.
plot(gof.out)
```

![](coevolution_files/figure-html/gof-1.png)

``` r


gof.in <- test_gof(ans.gof, IndegreeDistribution, varName = "friendship",
                   cumulative = FALSE, levls = 0:10)
gof.in
#> Siena Goodness of Fit ( IndegreeDistribution ), all periods
#> =====
#> Monte Carlo Mahalanobis distance test p-value:  0.78 
#> **Note: Only 10 statistics are necessary in the auxiliary function.
#> -----
#> One tailed test used  (i.e. estimated probability of greater distance than observation).
#> -----
#> Calculated joint MHD = ( 7.85 ) for current model.
plot(gof.in)
```

![](coevolution_files/figure-html/gof-2.png)

``` r


gof.drink <- test_gof(ans.gof, BehaviorDistribution, varName = "drinking",
                      cumulative = FALSE, levls = 1:5)
gof.drink
#> Siena Goodness of Fit ( BehaviorDistribution ), all periods
#> =====
#> Monte Carlo Mahalanobis distance test p-value:  0.919 
#> **Note: Only 4 statistics are necessary in the auxiliary function.
#> -----
#> One tailed test used  (i.e. estimated probability of greater distance than observation).
#> -----
#> Calculated joint MHD = ( 4.97 ) for current model.
plot(gof.drink)
```

![](coevolution_files/figure-html/gof-3.png)

[`?test_gof_auxiliary`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
describes more statistics, for example the triad census and
`egoAlterCombi` for the combination of network and behaviour.

## Alternative influence effects

Average similarity (`avSim`) and total similarity (`totSim`) are
different forms of influence. With average similarity, the influence of
each friend is smaller when a pupil has more friends; with total
similarity, each friend has the same influence. To compare, replace one
with the other and estimate again:

``` r

myeff.tot <- set_effect(myeff, avSim, depvar = "smoking",
                        covar1 = "friendship", include = FALSE)
myeff.tot <- set_effect(myeff.tot, totSim, depvar = "smoking",
                        covar1 = "friendship")
ans.tot <- siena(mydata, effects = myeff.tot, control_algo = algo,
                 batch = TRUE)
```
