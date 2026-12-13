# Access xtable in package xtable

Dummy function to allow access to xtable in package xtable

## Usage

``` r
xtable(x, ...)
```

## Arguments

- x:

  [`sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  object

- ...:

  Other arguments for
  [`xtable.sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)

## Value

Value returned from
[`xtable.sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)

## References

<https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Ruth Ripley

## See also

[`xtable.sienaFit`](https://stocnet.github.io/rsiena/reference/sienaFit.md)

## Examples

``` r

## The function is currently defined as
function (x, ...)
{
    xtable::xtable(x, ...)
  }
#> function (x, ...) 
#> {
#>     xtable::xtable(x, ...)
#> }
#> <environment: 0x788fa43c0>
if (FALSE) { # \dontrun{
myalgo <- set_algorithm_saom(nsub=2, n3=100, seed=1293)
mynet <- as_dependent_rsiena(array(c(tmp3, tmp4), dim=c(32, 32, 2)))
mydata <- make_data_rsiena(mynet)
myeff <- make_specification(mydata)
ans <- siena(mydata, effects=myeff, control_algo=myalgo, batch=TRUE)
ans
summary(ans)
xtable(ans, type="html", file="ans.html")
} # }
```
