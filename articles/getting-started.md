# Getting started with RSiena

This article shows a basic sequence of commands for estimating a
Stochastic Actor-oriented Model (SAOM) with RSiena.

``` r

library(RSiena)
```

## The data

We use the `s50` data that come with the package: an excerpt of 50
pupils from the Teenage Friends and Lifestyle Study, with friendship
networks at three waves, and the alcohol use and smoking of each pupil
at each wave. See

``` r

?s50
```

for a description.

``` r

dim(s501)
#> [1] 50 50
s501[1:6, 1:10]
#>   V1 V2 V3 V4 V5 V6 V7 V8 V9 V10
#> 1  0  0  0  0  0  0  0  0  0   0
#> 2  0  0  0  0  0  0  1  0  0   0
#> 3  0  0  0  1  0  0  0  0  1   0
#> 4  0  0  1  0  0  0  0  0  1   0
#> 5  0  0  0  0  0  0  0  0  0   0
#> 6  0  0  0  0  0  0  0  1  0   0
head(s50a)
#>   V1 V2 V3
#> 1  3  1  3
#> 2  2  2  2
#> 3  2  3  3
#> 4  2  3  2
#> 5  3  3  4
#> 6  4  4  4
```

If you have your own data in files, read them as matrices, for example
with `as.matrix(read.table("network1.dat"))`, and continue in the same
way.

## Roles of the variables

Each variable in a SIENA analysis has a role. The **dependent
variables** are the variables whose change is explained by the model.  
Here the dependent variable is the friendship network. First make a 50 ×
50 × 3 array of the three adjacency matrices, and then give it the role
of a dependent variable:

``` r

friendship <- as_dependent_rsiena(array(c(s501, s502, s503),
                                        dim = c(50, 50, 3)))
# what did we create?
friendship
#> Type         oneMode             
#> Observations 3                   
#> Nodeset      Actors (50 elements)
```

The **covariates** are explanatory variables.  
We use smoking at wave 1 as a constant actor covariate, and alcohol use
as a changing actor covariate:

``` r

smoke1  <- as_covariate_rsiena(s50s[, 1])
alcohol <- as_covariate_rsiena(s50a)
```

(Only the first wave of smoking is used here, to demonstrate the use of
a constant covariate.)  
Then put the variables together in one data object:

``` r

mydata <- make_data_rsiena(friendship, smoke1, alcohol)
# What did we create?
mydata
#> Dependent variables:  friendship 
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
#> Constant covariates for node set < Actors > : 
#>    smoke1
#> 
#> Changing covariates for node set < Actors > : 
#>    alcohol
```

`write_report(mydata)` writes a file with basic descriptive statistics
of the data to the working directory.  
Read it before you estimate a model: it shows, for example, the density,
the number of changes between waves, and the Jaccard index, which tells
whether there is enough stability between waves for a SAOM.

``` r

write_report(mydata)
```

## Specifying the model

The model specification is an *effects object*.
[`make_specification()`](https://stocnet.github.io/rsiena/reference/make_specification.md)
makes one that holds all the effects that are possible for this data.
Printing it to the console shows only the effects that are included in
the model - which is another way of saying that they are activated for
estimation.  
At the start, only a few basic effects included:

``` r

myeff <- make_specification(mydata)
myeff
#>   effectName                          include fix   test  initialValue parm
#> 1 constant friendship rate (period 1) TRUE    FALSE FALSE    4.69604   0   
#> 2 constant friendship rate (period 2) TRUE    FALSE FALSE    4.32885   0   
#> 3 outdegree (density)                 TRUE    FALSE FALSE   -1.46770   0   
#> 4 reciprocity                         TRUE    FALSE FALSE    0.00000   0
```

Requesting `effectsDocumentation(myeff)` gives a html table of all the
available effects in your current working directory. Chapter 13 of the
[RSiena
manual](https://github.com/stocnet/rsiena/releases/latest/download/RSiena_Manual.pdf)
describes each effect.  
Add structural effects for network closure, and effects of the
covariates: the sender (ego), receiver (alter), and similarity effects
of alcohol, and the similarity effect of smoking.

``` r

myeff <- set_effect(myeff, list(transTrip, outAct, inPop))
#>   effectNumber effectName            shortName include fix   test  initialValue
#> 1  23          transitive triplets   transTrip TRUE    FALSE FALSE          0  
#> 2  80          indegree - popularity inPop     TRUE    FALSE FALSE          0  
#> 3 117          outdegree - activity  outAct    TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
#> 2 0   
#> 3 0
myeff <- set_effect(myeff, list(egoX, altX, simX), covar1 = "alcohol")
#>   effectNumber effectName         shortName include fix   test  initialValue
#> 1 448          alcohol alter      altX      TRUE    FALSE FALSE          0  
#> 2 463          alcohol ego        egoX      TRUE    FALSE FALSE          0  
#> 3 509          alcohol similarity simX      TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
#> 2 0   
#> 3 0
myeff <- set_effect(myeff, simX, covar1 = "smoke1")
#>   effectNumber effectName        shortName include fix   test  initialValue
#> 1 325          smoke1 similarity simX      TRUE    FALSE FALSE          0  
#>   parm
#> 1 0
myeff
#>    effectName                          include fix   test  initialValue parm
#> 1  constant friendship rate (period 1) TRUE    FALSE FALSE    4.69604   0   
#> 2  constant friendship rate (period 2) TRUE    FALSE FALSE    4.32885   0   
#> 3  outdegree (density)                 TRUE    FALSE FALSE   -1.46770   0   
#> 4  reciprocity                         TRUE    FALSE FALSE    0.00000   0   
#> 5  transitive triplets                 TRUE    FALSE FALSE    0.00000   0   
#> 6  indegree - popularity               TRUE    FALSE FALSE    0.00000   0   
#> 7  outdegree - activity                TRUE    FALSE FALSE    0.00000   0   
#> 8  smoke1 similarity                   TRUE    FALSE FALSE    0.00000   0   
#> 9  alcohol alter                       TRUE    FALSE FALSE    0.00000   0   
#> 10 alcohol ego                         TRUE    FALSE FALSE    0.00000   0   
#> 11 alcohol similarity                  TRUE    FALSE FALSE    0.00000   0
```

## Estimating the model

The algorithm has many settings, but the defaults are usually good.  
By setting the random seed, you get the same results each time:

``` r

myalgo <- set_algorithm_saom(seed = 435123)
```

[`siena()`](https://stocnet.github.io/rsiena/reference/siena.md)
estimates the parameters. `batch = TRUE` writes short progress
information to the console instead of opening a window. The following
uses the default `batch = FALSE`; if you run this in `RStudio`, you may
see a little feather appearing in the taskbar for opening the window.

``` r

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
#>   0.1      Rate parameter period 1  7.3824  ( 1.3662   )             
#>   0.2      Rate parameter period 2  5.5939  ( 0.9582   )             
#> 
#> Other parameters: 
#>   1.  eval outdegree (density)     -1.6323  ( 0.3016   )    0.0343   
#>   2.  eval reciprocity              2.2394  ( 0.1964   )    0.0347   
#>   3.  eval transitive triplets      0.7818  ( 0.0905   )    0.0484   
#>   4.  eval indegree - popularity   -0.1168  ( 0.0659   )    0.0169   
#>   5.  eval outdegree - activity    -0.1505  ( 0.0475   )    0.0305   
#>   6.  eval smoke1 similarity        0.2440  ( 0.2243   )    0.0122   
#>   7.  eval alcohol alter           -0.0093  ( 0.0747   )   -0.0206   
#>   8.  eval alcohol ego              0.0911  ( 0.0867   )   -0.0844   
#>   9.  eval alcohol similarity       0.5757  ( 0.3108   )    0.0058   
#> 
#> Overall maximum convergence ratio:    0.1569 
#> 
#> 
#> Total of 2415 iteration steps.
```

### Convergence

Before you interpret the estimates, check the convergence of the
algorithm. All convergence t-ratios should be less than 0.1 in absolute
value, and the overall maximum convergence ratio should be less than
0.25:

``` r

ans$tconv.max
#>           [,1]
#> [1,] 0.1569105
```

If the convergence is not good enough, estimate again from the previous
result, with `prevAns`:

``` r

ans <- siena(mydata, effects = myeff, control_algo = myalgo,
             prevAns = ans, batch = TRUE)
```

`summary(ans)` gives more details, and the output text file in the
working directory gives different but also more details.

## Adding an effect

Add the transitive reciprocated triplets effect, which is an interaction
between transitivity and reciprocity, and estimate again. Because the
new model only adds an effect, the estimation can start from the
previous result, as indicated by the `prevAns` keyword:

``` r

myeff <- set_effect(myeff, transRecTrip)
#>   effectNumber effectName                  shortName    include fix   test 
#> 1 35           transitive recipr. triplets transRecTrip TRUE    FALSE FALSE
#>   initialValue parm
#> 1          0   0
ans1 <- siena(mydata, effects = myeff, control_algo = myalgo,
              prevAns = ans)
#> tcltk DLL is linked to '/opt/X11/lib/libX11.6.dylib'
#> Package tcltk not available, forcing use of batch mode
ans1
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                        Estimate   Standard   Convergence 
#>                                                     Error      t-ratio   
#> 
#> Rate parameters: 
#>   0.1      Rate parameter period 1      6.8452  ( 1.1808   )             
#>   0.2      Rate parameter period 2      5.3852  ( 0.8878   )             
#> 
#> Other parameters: 
#>    1. eval outdegree (density)         -1.7381  ( 0.3118   )    0.0108   
#>    2. eval reciprocity                  2.6705  ( 0.2625   )   -0.0087   
#>    3. eval transitive triplets          1.1739  ( 0.1579   )   -0.0401   
#>    4. eval transitive recipr. triplets -0.6743  ( 0.2240   )   -0.0325   
#>    5. eval indegree - popularity       -0.1356  ( 0.0645   )   -0.0025   
#>    6. eval outdegree - activity        -0.1593  ( 0.0501   )   -0.0015   
#>    7. eval smoke1 similarity            0.2123  ( 0.2143   )    0.0752   
#>    8. eval alcohol alter               -0.0213  ( 0.0727   )   -0.0199   
#>    9. eval alcohol ego                  0.0767  ( 0.0825   )   -0.0482   
#>   10. eval alcohol similarity           0.4964  ( 0.2841   )   -0.0208   
#> 
#> Overall maximum convergence ratio:    0.1466 
#> 
#> 
#> Total of 2586 iteration steps.
```

## Testing parameters

To test a single parameter, divide the estimate by its standard error,
and compare the result with a standard normal distribution (with a
critical value of about 2).
[`test_parameter()`](https://stocnet.github.io/rsiena/reference/test_parameter.md)
performs the test. The parameters are numbered as in the table above
(the rate parameters are not counted).  
For example, the test of alcohol similarity:

``` r

(alcsim <- which(ans1$effects$shortName == "simX" &
                ans1$effects$interaction1 == "alcohol"))
#> [1] 10
test_parameter(ans1, tested = alcsim)
#> Tested effects:
#>  alcohol similarity 
#> chi-squared = 3.05, d.f. = 1; standard error = 0.284; one-sided Z = 1.75; two-sided p = 0.081.
```

A joint test of the three alcohol effects:

``` r

test_parameter(ans1, tested = 7:9)
#> Tested effects:
#>  smoke1 similarity 
#>  alcohol alter 
#>  alcohol ego 
#> chi-squared = 1.51, d.f. = 3; two-sided p = 0.679.
```

A single effect can be significant while a joint test of several effects
is not, because the other effects add little to the model.

## Next steps

- Make alcohol use a dependent behavior variable, to study selection and
  influence together: see [Co-evolution of networks and
  behavior](https://stocnet.github.io/rsiena/articles/coevolution.md).
- For more about model specification, estimation, and the tests that are
  available: see [Specifying and estimating a
  model](https://stocnet.github.io/rsiena/articles/model-estimation.md).

## Try it yourself

1.  Drop the effect of smoking similarity, using
    `set_effect(..., include = FALSE)`, and estimate the model again.
    Give the new effects object and the new results new names, so that
    you can compare the two models.  
    For this purpose, you could use the function `combi.sienaFit`.
2.  Replace the three effects of alcohol with the single effect of
    alcohol similarity, and estimate again.
