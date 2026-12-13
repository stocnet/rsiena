# Simulation Investigation for Empirical Network Analysis

Fits statistical models to longitudinal sets of networks, and to
longitudinal sets of networks and behavioral variables. Not only
one-mode networks but also two-mode networks and multivariate networks
are allowed. The models are stochastic actor-oriented models, described
in Snijders (2017).

Recent versions of the package are distributed through GitHub, see
<https://github.com/stocnet/rsiena/>.

Bug reports can be submitted at
<https://github.com/stocnet/rsiena/issues>.

## Details

The main flow of operations of this package is as follows.

Data objects can be created from matrices and vectors using
[`as_dependent_rsiena`](https://stocnet.github.io/rsiena/reference/as_dependent_rsiena.md),  
[`as_covariate_rsiena`](https://stocnet.github.io/rsiena/reference/as_covariate_rsiena.md),
possibly
[`as_composition_rsiena`](https://stocnet.github.io/rsiena/reference/as_composition_siena.md),  
and finally
[`make_data_rsiena`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md).

Effects are selected using an
[`sienaEffects`](https://stocnet.github.io/rsiena/reference/make_specification.md)
object, which can be created using
[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md)
and may be further specified by
[`set_effect`](https://stocnet.github.io/rsiena/reference/set_effect.md),
and
[`set_interaction`](https://stocnet.github.io/rsiena/reference/set_interaction.md).

Control of the model family, the estimation algorithm, and the output
produced requires control objects that define the settings of the
algorithm, and which can be created by
[`set_algorithm_saom`](https://stocnet.github.io/rsiena/reference/set_algorithm_saom.md),
[`set_model_saom`](https://stocnet.github.io/rsiena/reference/set_algorithm_saom.md),
and
[`set_output_saom`](https://stocnet.github.io/rsiena/reference/set_algorithm_saom.md).

Function [`siena`](https://stocnet.github.io/rsiena/reference/siena.md)
is used to fit a model. Function
[`test_gof`](https://stocnet.github.io/rsiena/reference/test_gof.md) can
be used for studying goodness of fit.

Version 1.6 has established an overhaul of the function names used,
while retaining the old function names for backward compatibility.

A general introduction to the method is available in the tutorial paper
Snijders, van de Bunt, and Steglich (2010). Next to the help pages, more
detailed help is available in the manual (see below) and a lot of
information is at the website (also see below).

|                     |                                                  |
|---------------------|--------------------------------------------------|
| Package:            | RSiena                                           |
| Type:               | Package                                          |
| Version:            | 1.6.15                                           |
| Date:               | 2026-12-10                                       |
| Depends:            | R (\>= 4.5.0)                                    |
| Imports:            | Matrix, lattice, parallel, MASS, methods, xtable |
| Suggests:           | network, tools, codetools, tcltk                 |
| SystemRequirements: | GNU make                                         |
| License:            | GPL-2 \| GPL-3                                   |
| LazyData:           | yes                                              |
| NeedsCompilation:   | yes                                              |
| BuildResaveData:    | no                                               |

## Author

Ruth Ripley, Krists Boitmanis, Tom Snijders, Felix Schoenenberger, Nynke
Niezink, Christian Steglich, Viviana Amati, Michael Schweinberger.
Contributions by Josh Lospinoso, Charlotte Greenan, Johan Koskinen, Mark
Ortmann, Natalie Indlekofer, Mark Huisman, Christoph Stadtfeld, Per
Block, Marion Hoffman, Robert Hellpap, Alvaro Uzaheta, Robert Krause,
James Hollway, Daniel Gotthardt, and Steffen Triebel.

Maintainer: Christian Steglich \<c.e.g.steglich@rug.nl\>

## References

Amati, V., Schoenenberger, F., and Snijders, T.A.B. (2015), Estimation
of stochastic actor-oriented models for the evolution of networks by
generalized method of moments. *Journal de la Societe Francaise de
Statistique* **156**, 140–165.

Amati, V., Schoenenberger, F., and Snijders, T.A.B. (2019),
Contemporaneous statistics for estimation in stochastic actor-oriented
co-evolution models. *Psychometrika* **84**, 1068–1096.

Greenan, C. (2015), *Evolving Social Network Analysis: developments in
statistical methodology for dynamic stochastic actor-oriented models*.
DPhil dissertation, University of Oxford.

Niezink, N.M.D., and Snijders, T.A.B. (2017), Co-evolution of Social
Networks and Continuous Actor Attributes. *The Annals of Applied
Statistics* **11**, 1948–1973.

Schweinberger, M., and Snijders, T.A.B. (2007), Markov models for
digraph panel data: Monte Carlo based derivative estimation.
*Computational Statistics and Data Analysis* **51**, 4465–4483.

Snijders, T.A.B. (2001), The statistical evaluation of social network
dynamics. *Sociological Methodology* **31**, 361–395.

Snijders, T.A.B. (2017), Stochastic Actor-Oriented Models for Network
Dynamics. *Annual Review of Statistics and Its Application* **4**,
343–363.

Snijders, T.A.B., Koskinen, J., and Schweinberger, M. (2010). Maximum
likelihood estimation for social network dynamics. *Annals of Applied
Statistics* **4**, 567–588.

Snijders, T.A.B., Steglich, C.E.G., and Schweinberger, Michael (2007),
Modeling the co-evolution of networks and behavior. Pp. 41–71 in
*Longitudinal models in the behavioral and related sciences*, edited by
van Montfort, K., Oud, H., and Satorra, A.; Lawrence Erlbaum.

Steglich, C.E.G., Snijders, T.A.B., and Pearson, M.A. (2010), Dynamic
networks and behavior: Separating selection from influence.
*Sociological Methodology* **40**, 329–393. Information about the
implementation of the algorithm is in
<https://www.stats.ox.ac.uk/~snijders/siena/Siena_algorithms.pdf>.

Further see <https://www.stats.ox.ac.uk/~snijders/siena/> and  
<https://github.com/stocnet/rsiena/wiki>.

## See also

[`siena`](https://stocnet.github.io/rsiena/reference/siena.md)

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
summary(ans)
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
#> Covariance matrix of estimates (correlations below diagonal)
#> 
#>        1.224       -0.059        0.010        0.226        0.006        0.056       -0.434
#>       -0.293        0.033       -0.043       -0.038        0.000       -0.007        0.041
#>        0.031       -0.786        0.090        0.018       -0.001       -0.017        0.045
#>        0.428       -0.433        0.126        0.228       -0.008        0.112       -0.424
#>        0.022       -0.011       -0.017       -0.068        0.058       -0.025        0.069
#>        0.128       -0.095       -0.144        0.599       -0.266        0.153       -0.451
#>       -0.317        0.180        0.120       -0.718        0.232       -0.933        1.531
#> 
#> Derivative matrix of expected statistics X by parameters:
#> 
#>        9.095        3.408        2.823       -0.955       -0.115        4.561        3.547
#>       16.371      120.712       90.386        0.388        3.471        1.938      -14.501
#>        0.842       57.358       61.473       -2.008       -0.067        1.011       -9.139
#>       -2.666        7.969        0.312       13.883        0.346        6.497        5.181
#>       -3.538        0.420        6.274        6.111       26.859        7.660        8.073
#>        6.693       -6.577       -2.947        5.176        5.433       91.367       58.736
#>        2.398       -4.003       -5.029        4.248        0.860       30.510       25.864
#> 
#> Covariance matrix of X (correlations below diagonal):
#> 
#>       77.866       22.722        8.094       -6.403       -4.997        1.065       -0.608
#>        0.234      120.680       91.680       -3.401       -3.797       -4.461      -21.884
#>        0.093        0.844       97.736       -4.249       -0.233       -1.681      -20.549
#>       -0.156       -0.067       -0.092       21.621       11.120        9.115        5.349
#>       -0.090       -0.055       -0.004        0.382       39.164       13.445       18.626
#>        0.011       -0.036       -0.015        0.175        0.192      125.097       87.336
#>       -0.007       -0.192       -0.200        0.111        0.286        0.751      108.109
```
