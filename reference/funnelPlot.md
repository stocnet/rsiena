# Plot function for a list of sienaFit objects

Draws a funnel plot for a list of sienaFit objects that all have
estimated the same parameter.

## Usage

``` r
funnelPlot(anslist, k, threshold=NULL, origin=TRUE,
           plotAboveThreshold=TRUE, verbose=TRUE, ...)
```

## Arguments

- anslist:

  A list of object of class `sienaFit`.

- k:

  The number of the parameter to be plotted.

- threshold:

  threshold for standard errors: all estimations where the standard
  error for parameter `k` is larger than this threshold will be
  disregarded.

- origin:

  Boolean: whether to include the origin in the plot, if all estimates
  have the same sign.

- plotAboveThreshold:

  Boolean: whether to include the estimates for which the standard error
  is larger than `threshold`, and plot them with an asterisk at
  `se=threshold`.

- verbose:

  Boolean: whether to report in the console all estimates omitted,
  because either their standard error is larger than `threshold`, or
  they were fixed.

- ...:

  For extra arguments (passed to `plot`).

## Details

The function `funnelPlot` plots estimates against standard errors for a
given effect `k`, with red reference lines added at the two-sided
significance threshold 0.05. Effects for which a score test was
requested are not plotted (and reported to the console if `verbose`).  
If not all effects with number `k` are the same in all `sienaFit`
objects, a warning is given. The effect name for the first object is
used as the plot title.  
Another funnel plot is available as
[`print.sienaMeta`](https://stocnet.github.io/rsiena/reference/print.sienaMeta.md).

## Value

The two-column matrix of values of the plotted points is invisibly
returned.  

## Author

Tom Snijders

## See also

[`meta_siena`](https://stocnet.github.io/rsiena/reference/meta_siena.md),
[`print.sienaMeta`](https://stocnet.github.io/rsiena/reference/print.sienaMeta.md)

## Examples

``` r
# A meta-analysis for three groups does not make much sense.
# But using three groups shows the idea.
Group1 <- as_dependent_rsiena(array(c(N3401, HN3401), dim=c(45, 45, 2)))
Group3 <- as_dependent_rsiena(array(c(N3403, HN3403), dim=c(37, 37, 2)))
Group4 <- as_dependent_rsiena(array(c(N3404, HN3404), dim=c(33, 33, 2)))
dataset.1 <- make_data_rsiena(Friends = Group1)
dataset.3 <- make_data_rsiena(Friends = Group3)
dataset.4 <- make_data_rsiena(Friends = Group4)
OneAlgorithm <- set_algorithm_saom(nsub=1, n3=50, seed=123)
effects.1 <- make_specification(dataset.1)
effects.3 <- make_specification(dataset.3)
effects.4 <- make_specification(dataset.4)
ans.1 <- siena(dataset.1, effects=effects.1, 
              control_algo=OneAlgorithm, batch=TRUE)
ans.3 <- siena(dataset.3, effects=effects.3, 
              control_algo=OneAlgorithm, batch=TRUE)
ans.4 <- siena(dataset.4, effects=effects.4, 
              control_algo=OneAlgorithm, batch=TRUE)
funnelPlot(list(ans.1, ans.3, ans.4), k=2)

funnelPlot(list(ans.1, ans.3, ans.4), k=2, origin=FALSE)
```
