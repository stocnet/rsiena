# Function to create a changing covariate object.

This function creates a changing covariate object from a matrix.  
It now is superseded by function
[`as_covariate_rsiena`](https://stocnet.github.io/rsiena/reference/as_covariate_rsiena.md).

## Usage

``` r
varCovar(val, centered=TRUE, nodeSet="Actors",  warn=TRUE,
  imputationValues=NULL)
```

## Arguments

- val:

  Matrix of covariate values, one row for each actor, one column for
  each period.

- centered:

  Boolean: if TRUE, then the overall mean value is subtracted.

- nodeSet:

  Character string containing the name of the associated node set. If
  the entire data set contains more than one node set, then the node
  sets must be specified in all data objects.

- warn:

  Logical: is a warning given if all values are `NA`, or all non-missing
  values are the same.

- imputationValues:

  Matrix of covariate values of same dimensions as `val`, to be used for
  imputation of `NA` values (if any) in `val`. Must not contain any
  `NA`.

## Details

When part of a Siena data object, the covariate is assumed to be
associated with node set `nodeSet` of the Siena data object. In
practice, the node set needs to be specified only in the case of the use
of the covariate with a two-mode network.  
If there are any `NA` values in `val`, and `imputationValues` is given,
then the corresponding elements of `imputationValues` are used for
imputation. If `imputationValues` is `NULL`, imputation is by the
overall mean value. In both cases, cases with imputed values are not
used for calculating target statistics (see the manual).  
The value of the changing covariate for wave `m` is supposed in the
simulations to be valid in the whole period from wave `m` to wave `m+1`.
If the data set has `M` waves, this means that the values, if any, for
wave `M` will not be used. Therefore, the number of columns can be `M`
or `M-1`; if the former, the values in the last column will not be used.

## Value

Returns the covariate as an object of class "varCovar", in which form it
can be used as an argument to
[`make_data_rsiena`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md).

## References

See <https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Ruth Ripley

## See also

[`make_data_rsiena`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md),
[`as_covariate_rsiena`](https://stocnet.github.io/rsiena/reference/as_covariate_rsiena.md),
[`as_nodeset_rsiena`](https://stocnet.github.io/rsiena/reference/as_nodeset_rsiena.md)

## Examples

``` r
myvarCovar <- as_covariate_rsiena(s50a)
senders <- as_nodeset_rsiena(50, nodeSetName="senders")
receivers <- as_nodeset_rsiena(30, nodeSetName="receivers")
senders.covariate <- as_covariate_rsiena(s50a, nodeSet="senders")
receivers.covariate <- as_covariate_rsiena(s50s[1:30,], nodeSet="receivers")
```
