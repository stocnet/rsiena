# Summary method for Iterative Weighted Least Squares Models

`summary` method for objects of class `"iwlsm"`

## Usage

``` r
# S3 method for class 'iwlsm'
summary(object, method = c("XtX", "XtWX"),
 correlation = FALSE, ...)
```

## Arguments

- object:

  the fitted model. This is assumed to be the result of some fit that
  produces an object inheriting from the class `iwlsm`, in the sense
  that the components returned by the `iwlsm` function will be
  available.

- method:

  Should the weighted (by the IWLS weights) or unweighted cross-products
  matrix be used?

- correlation:

  logical. Should correlations be computed (and printed)?

- ...:

  arguments passed to or from other methods.

## Value

If printing takes place, only a null value is returned. Otherwise, a
list is returned with the following components. Printing always takes
place if this function is invoked automatically as a method for the
`summary` function.

- correlation:

  The computed correlation coefficient matrix for the coefficients in
  the model.

- cov.unscaled:

  The unscaled covariance matrix; i.e, a matrix such that multiplying it
  by an estimate of the error variance produces an estimated covariance
  matrix for the coefficients.

- sigma:

  The scale estimate.

- stddev:

  A scale estimate used for the standard errors.

- df:

  The number of degrees of freedom for the model and for residuals.

- coefficients:

  A matrix with three columns, containing the coefficients, their
  standard errors and the corresponding t statistic.

- terms:

  The terms object used in fitting this model.

## Details

This function is a method for the generic function
[`summary()`](https://rdrr.io/r/base/summary.html) for class `"iwlsm"`.
It can be invoked by calling `summary(x)` for an object `x` of the
appropriate class, or directly by calling `summary.iwlsm(x)` regardless
of the class of the object.

## References

Venables, W. N. and Ripley, B. D. (2002), *Modern Applied Statistics
with S.* Fourth edition. Springer. See also
<https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Adapted by Ruth Ripley

## See also

[`summary`](https://rdrr.io/r/base/summary.html)

## Examples

``` r
if (FALSE) { # \dontrun{
##not enough data here for a sensible example, but shows the idea.
myalgo <- sienaAlgorithmCreate(nsub=2, n3=100)
mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mydata1 <- make_data_rsiena(mynet1)
mydata2 <- make_data_rsiena(mynet2)
myeff1 <- make_specification(mydata1)
myeff2 <- make_specification(mydata2)
myeff1 <- set_effect(myeff1, transTrip)
myeff2 <- set_effect(myeff2, transTrip)
myeff1 <- set_effect(myeff1, cycle3)
myeff2 <- set_effect(myeff2, cycle3)
ans1 <- siena(mydata1, effects=myeff1, control_algo=myalgo, batch=TRUE)
ans2 <- siena(mydata2, effects=myeff2, control_algo=myalgo, batch=TRUE)
meta <- meta_siena(ans1, ans2)
metadf <- split(meta$thetadf, meta$thetadf$effects)[[1]]
metalm <- iwlsm(theta ~ tconv, metadf, ses=se^2)
summary(metalm)
} # }
```
