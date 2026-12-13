# Functions to assess the dynamics of relative importance of effects between observation moments

The function `interpret_size_dynamics` returns the relative importance
of effects in a SAOM according to the measure of relative importance
described in Indlekofer and Brandes (2013). More precisely, it returns
aggregates of relative importances over simulated ministeps between
observation moments as described in Section 3.2 of this paper but only
for the starting observation at each period. The measure is based on the
influence of effects on simulated micro-steps and takes the complete
model specification into account. Therefore, required arguments are the
analysed data given as a `siena` data object (necessary for the
micro-steps simulations) as well as the complete model specification
represented either by an estimated `sienaFit` object or by the triple
consisting of a suitable parameter vector `theta` and the corresponding
`sienaAlgorithm` and `sienaEffects` objects.

## Usage

``` r
interpret_size_dynamics(data, ans=NULL, theta=NULL,
     algorithm=NULL, effects=NULL, depvar=NULL,
     intervalsPerPeriod=NULL, n3 = NULL, useChangeContributions=FALSE,
     silent=TRUE, seed=NULL)
  # S3 method for class 'sienaRIDynamics'
plot(x, staticRI=NULL, col=NULL,
     ylim=NULL, width=NULL, height=NULL, legend=TRUE,
     legendColumns=NULL, legendHeight=NULL, cex.legend=NULL, ...)
```

## Arguments

- data:

  `siena` data object representing the analyzed data and resulting from
  a call to
  [`sienaDataCreate`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md).

- ans:

  `sienaFit` object resulting from a call to
  [`siena07`](https://stocnet.github.io/rsiena/reference/siena.md). The
  `sienaFit` object contains all necessary information on the model
  specification, in particular, the vector of parameter values
  `ans$theta`, the used algorithm for estimation `ans$x`, and
  information on included model effects `ans$effects`. If `ans` is a
  valid `sienaFit` object, the calculations of relative importances are
  based on `ans$theta`, `ans$x`, and `ans$effects`. Alternatively, the
  necessary information can be given directly as a suitable parameter
  vector `theta`, a `sienaAlgorithm` object, and a `sienaEffects`
  object. In this case, `ans` has to be unspecified (i.e., `ans=NULL`).

- theta:

  Vector of parameter values of effects included in the model. Length of
  `theta` has to be equal to the number of included effects (rate
  effects as well as evaluation effects).

- algorithm:

  `sienaAlgorithm` object as resulting from a call to
  [`sienaAlgorithmCreate`](https://stocnet.github.io/rsiena/reference/set_algorithm_saom.md).
  Works only for estimation by Method of Moments (i.e., if
  `maxlike = FALSE`).

- effects:

  `sienaEffects` object specifying which effects are included the model.

- depvar:

  If the model contains more than one dependent variable, it has to be
  specified for which dependent variable the relative importances of
  associated effects should be determined. Only those simulated
  ministeps that refer to the selected dependent variable are considered
  in the aggregated values of relative importance of the corresponding
  effects. If `depvar=NULL`, relative importances will be determined for
  the first element in the list of dependent variables of `data`
  (`attr(data$depvars,"names")[1]`).

- intervalsPerPeriod:

  For analyzing the dynamics of relative importances between observation
  moments, the time interval between observation moments is divided
  into  
  `intervalsPerPeriod` subintervals. The values of relative importance
  are aggregated over all ministeps of one subinterval. Default value is
  10 subintervals per period.

- n3:

  Integer specifying the number of chains to be simulated. Defaults to
  the value in `algorithm` or what was set when estimating `ans`. A very
  large value will result in a long computation time and large memory
  usage.

- silent:

  Logical specifying whether output during internal
  [`siena`](https://stocnet.github.io/rsiena/reference/siena.md) calls
  should be suppressed. Default is `TRUE`.

- seed:

  Integer specifying the seed for random number generation during
  internal
  [`siena`](https://stocnet.github.io/rsiena/reference/siena.md) calls.

- useChangeContributions:

  Logical specifying whether previously extracted change contributions
  should be used instead of rerunning phase 3 simulations.

- x:

  `interpret_size_dynamics` object resulting from a call to  
  `interpret_size_dynamics`.

- staticRI:

  [`sienaRI`](https://stocnet.github.io/rsiena/reference/interpret_size.md)
  object corresponding to the same model and data as `x`. If `staticRI`
  is specified, the expected relative importances of effects at
  observation moment are indicated in the plot by circlets at the
  beginning of each period.

- col:

  Colors used in the plot. If `col=NULL` a default color scheme is used.

- ylim:

  A vector of two numbers specifying the maximum and minimum value of
  the y-range visible in the plot. If `ylim=NULL` default values are
  used.

- width:

  Width of the plot. If `width=NULL` a default value is used.

- height:

  Height of the plot. If `height=NULL` a default value is used.

- legend:

  Boolean: if `TRUE` a legend is added to the plot. `x$effectNames` are
  used as labels.

- legendColumns:

  Number of columns in legend. If `legendColumns=NULL` a default value
  is used. Only effective if `legend=TRUE`.

- legendHeight:

  Height of legend. If `legendHeight=NULL` a default value is used. Only
  effective if `legend=TRUE`.

- cex.legend:

  Specifies the relative font size of legend labels.

- ...:

  Other arguments.

## Details

`interpret_size_dynamics` takes the data as well as the complete model
specification into account. Therefore, necessary arguments are the
analyzed data given as a `siena` data object as well as the complete
model specification represented either by an estimated `sienaFit` object
or by the triple consisting of a suitable parameter vector `theta` and
the corresponding `sienaAlgorithm` and `sienaEffects` objects.

Note that `interpret_size_dynamics` works only with Method of Moments  
(i.e., for `sienaAlgorithm` objects with `maxlike = FALSE`).

If `ans` is a valid `sienaFit` object that resulted from a call to
[`siena07`](https://stocnet.github.io/rsiena/reference/siena.md) with
unconditional estimation (i.e., for `sienaAlgorithm` objects with
`cond = FALSE`), the calculations of relative importances are based on
`ans$theta`, `ans$x`, and `ans$effects`. (Note that if the estimation of
`ans` has been conditional on a dependent variable, it is necessary to
give the associated `sienaEffects` object explicitly to
`interpret_size_dynamics`).

Alternatively, the necessary information can be given directly as a
suitable parameter vector `theta` (containing necessary rate and
evaluation parameters), a `sienaAlgorithm` object,  
and a `sienaEffects` object. In this case, `ans` has to be unspecified,
i.e., `ans=NULL`.

If the sienaFit object `ans` was already estimated with
`returnChangeContributions=TRUE`, the change contributions are stored in
`ans$changeContributions` and can be used to estimate the relative
importances of effects in `interpret_size_dynamics` without running any
additional simulations. In this case, `useChangeContributions` has to be
set to `TRUE` and `n3` is ignored, since the number of chains is
determined by the previous `siena07` run. If
`useChangeContributions=FALSE`, new chains are simulated internally with
`siena07` and the change contributions are calculated from these chains.
The number of simulations is determined by the value of `n3` or the
value of `algorithm$n3` if `algorithm` is specified. Otherwise, it
defaults to the value of `ans$n3` if `ans` is specified.

## Value

`interpret_size_dynamics` returns an object of class `sienaRIDynamics`.

A returned `interpret_size_dynamics` object stores the relative
importances of effects in simulated mini-steps aggregated to
`intervalsPerPeriod` averages per period. For details, see Section 3.2
of Indlekofer and Brandes (2013).

A `interpret_size_dynamics` object consists of following components:

- `intervalValues`:

  the relative importances of included effects for simulated ministeps
  of the considered dependent variable aggregated over subintervals.

- `dependentVariable`:

  the name of the dependent variable the results refer to.

- `effectNames`:

  the names of considered effects.

## See also

[`sienaRI`](https://stocnet.github.io/rsiena/reference/interpret_size.md)
and [`siena07`](https://stocnet.github.io/rsiena/reference/siena.md)

## References

Indlekofer, N. and Brandes, U. (2013), Relative Importance of Effects in
Stochastic Actor-oriented Models. *Network Science*, **1 (3)**, 275–297.

## Author

Natalie Indlekofer, Tom Snijders, Daniel Gotthardt

## Examples

``` r

myalgo <- set_algorithm_saom(nsub=1, n3=32, seed=1777, cond=FALSE)
myout <- set_output_saom(returnChangeContributions=TRUE)
mynet1 <- as_dependent_rsiena(array(c(tmp3, tmp4), dim=c(32, 32, 2)))
mydata <- make_data_rsiena(mynet1)
mymodel <- make_specification(mydata)
mymodel <- set_effect(mymodel, list(inPop, outAct, transTrip))
#>   effectNumber effectName            shortName include fix   test  initialValue
#> 1  20          transitive triplets   transTrip TRUE    FALSE FALSE          0  
#> 2  77          indegree - popularity inPop     TRUE    FALSE FALSE          0  
#> 3 114          outdegree - activity  outAct    TRUE    FALSE FALSE          0  
#>   parm
#> 1 0   
#> 2 0   
#> 3 0   
(ans <- siena(mydata, effects=mymodel,
            control_algo=myalgo, control_out=myout, batch=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                       Estimate   Standard   Convergence 
#>                                                    Error      t-ratio   
#>   1. rate basic rate parameter mynet1  3.1976  ( 3.0816   )   0.1236    
#>   2. eval outdegree (density)         -0.8556  ( 1.2786   )   0.2902    
#>   3. eval reciprocity                  1.2236  ( 2.2448   )   0.2086    
#>   4. eval transitive triplets          0.4165  ( 0.1760   )   0.2192    
#>   5. eval indegree - popularity       -0.1403  ( 0.1125   )   0.2630    
#>   6. eval outdegree - activity        -0.0239  ( 0.0340   )   0.2946    
#> 
#> Overall maximum convergence ratio:    0.3298 
#> 
#> 
#> Total of 314 iteration steps.
#> 

RIDynamics1 <- interpret_size_dynamics(mydata, ans=ans,
                 useChangeContributions=TRUE)
RIDynamics1
#> 
#>   Relative importance of effects in micro-steps of 
#>  dependent variable 'mynet1'. 
#>  
#>   Periods between observations are divided into 10 intervals. 
#>  
#>   Displayed results are aggregations over intervals:
#> 
#> 
#> Period 1:
#>                                                     int 1     int 2     int 3     int 4     int 5     
#>  
#>   1. eval outdegree (density)                       0.2379    0.2358    0.2337    0.2393    0.2515  
#>   2. eval reciprocity                               0.2173    0.2142    0.2033    0.1883    0.1702  
#>   3. eval transitive triplets                       0.2064    0.2154    0.2346    0.2372    0.2336  
#>   4. eval indegree - popularity                     0.2624    0.2616    0.2529    0.2553    0.2672  
#>   5. eval outdegree - activity                      0.0728    0.0698    0.0724    0.0768    0.0744  
#> 
#>                                                     int 6     int 7     int 8     int 9     int 10    
#>  
#>   1. eval outdegree (density)                       0.2416    0.2370    0.2421    0.2388    0.2331  
#>   2. eval reciprocity                               0.1791    0.1793    0.1695    0.1625    0.1648  
#>   3. eval transitive triplets                       0.2381    0.2486    0.2493    0.2630    0.2649  
#>   4. eval indegree - popularity                     0.2624    0.2565    0.2615    0.2579    0.2584  
#>   5. eval outdegree - activity                      0.0756    0.0755    0.0745    0.0747    0.0757  
#> 
plot(RIDynamics1)


myalgo2 <- set_algorithm_saom(nsub=1, n3=32, seed=1777, cond=TRUE)
(ans2 <- siena(mydata, effects=mymodel, control_algo=myalgo2,
            control_out=myout, batch=TRUE))
#> Estimates, standard errors and convergence t-ratios
#> 
#>                                 Estimate   Standard   Convergence 
#>                                              Error      t-ratio   
#> 
#> Rate parameters: 
#>   0       Rate parameter         3.2099  ( 0.4852   )             
#> 
#> Other parameters: 
#>   1. eval outdegree (density)   -0.8200  ( 1.4124   )   -0.1172   
#>   2. eval reciprocity            1.2169  ( 0.4959   )    0.0336   
#>   3. eval transitive triplets    0.4289  ( 0.2500   )    0.0836   
#>   4. eval indegree - popularity -0.1452  ( 0.2813   )   -0.1088   
#>   5. eval outdegree - activity  -0.0262  ( 0.0498   )   -0.0090   
#> 
#> Overall maximum convergence ratio:    0.3541 
#> 
#> 
#> Total of 312 iteration steps.
#> 

RIDynamics2 <- interpret_size_dynamics(mydata, ans=ans2, effects=mymodel)
RIDynamics2
#> 
#>   Relative importance of effects in micro-steps of 
#>  dependent variable 'mynet1'. 
#>  
#>   Periods between observations are divided into 10 intervals. 
#>  
#>   Displayed results are aggregations over intervals:
#> 
#> 
#> Period 1:
#>                                                     int 1     int 2     int 3     int 4     int 5     
#>  
#>   1. eval outdegree (density)                       0.2236    0.2306    0.2331    0.2307    0.2280  
#>   2. eval reciprocity                               0.2111    0.1981    0.1875    0.1854    0.1837  
#>   3. eval transitive triplets                       0.2135    0.2188    0.2233    0.2294    0.2339  
#>   4. eval indegree - popularity                     0.2609    0.2594    0.2626    0.2642    0.2635  
#>   5. eval outdegree - activity                      0.0752    0.0775    0.0780    0.0747    0.0754  
#> 
#>                                                     int 6     int 7     int 8     int 9     int 10    
#>  
#>   1. eval outdegree (density)                       0.2273    0.2328    0.2218    0.2241    0.2167  
#>   2. eval reciprocity                               0.1808    0.1729    0.1701    0.1632    0.1699  
#>   3. eval transitive triplets                       0.2360    0.2329    0.2614    0.2595    0.2651  
#>   4. eval indegree - popularity                     0.2651    0.2692    0.2550    0.2580    0.2500  
#>   5. eval outdegree - activity                      0.0751    0.0766    0.0760    0.0797    0.0825  
#> 

myalgo3 <- sienaAlgorithmCreate(nsub=1, n3=32, seed=1777, cond=TRUE)
#> If you use this algorithm object, siena07 will create/use an output file Siena.txt .
RIDynamics3 <- interpret_size_dynamics(data=mydata,
             theta=c(ans2$rate,ans2$theta),
             algorithm=myalgo3, effects=mymodel, intervalsPerPeriod=4)
RIDynamics3
#> 
#>   Relative importance of effects in micro-steps of 
#>  dependent variable 'mynet1'. 
#>  
#>   Periods between observations are divided into 4 intervals. 
#>  
#>   Displayed results are aggregations over intervals:
#> 
#> 
#> Period 1:
#>                                                     int 1     int 2     int 3     int 4     
#>  
#>   1. eval outdegree (density)                       0.2303    0.2334    0.2316    0.2229  
#>   2. eval reciprocity                               0.2040    0.1893    0.1782    0.1686  
#>   3. eval transitive triplets                       0.2250    0.2331    0.2444    0.2703  
#>   4. eval indegree - popularity                     0.2622    0.2674    0.2687    0.2550  
#>   5. eval outdegree - activity                      0.0785    0.0768    0.0771    0.0832  
#> 


if (FALSE) { # \dontrun{

myalgo4 <- set_algorithm_saom(nsub=1, n3=32)
mynet2 <-  as_dependent_rsiena(array(c(s501, s502, s503), dim=c(50, 50, 3)))
mybeh <-  as_dependent_rsiena(s50a, type="behavior")
mydata2 <- make_data_rsiena(mynet2, mybeh)
mymodel2 <- make_specification(mydata2)
mymodel2 <- set_effect(mymodel2, list(inPop, outAct, transTrip))

(ans3 <- siena(mydata2, effects=mymodel2, control_algo=myalgo4,
            control_out=myout,  batch=TRUE))

RIDynamics4 <- interpret_size_dynamics(mydata2, ans=ans3, depvar="mybeh")
RIDynamics4

RI5 <- interpret_size(ans3, data=mydata2)

RIDynamics5 <- interpret_size_dynamics(mydata2, ans=ans3,
                                       depvar="mynet2", n3 = 50)
RIDynamics5
plot(RIDynamics5, staticRI=RI5[[1]])
} # }
```
