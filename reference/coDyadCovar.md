# Function to create a constant dyadic covariate object

This function creates a constant dyadic covariate object from a
matrix.  
This function now is superseded by function
[`as_covariate_rsiena`](https://stocnet.github.io/rsiena/reference/as_covariate_rsiena.md).

## Usage

``` r
coDyadCovar(val, centered=TRUE, nodeSets=c("Actors", "Actors"),
     warn=TRUE, sparse=inherits(val,"TsparseMatrix"), 
     type=c("oneMode", "bipartite"))
```

## Arguments

- val:

  Matrix of covariate values. May be sparse, of type `"TsparseMatrix"`.

- centered:

  Boolean: if TRUE, then the mean value is subtracted.

- nodeSets:

  The name of the node sets with which this covariate is associated. If
  the entire data set contains more than one node set, then the node
  sets must be specified in all data objects.

- warn:

  Logical: is a warning given if all values are `NA`, or all non-missing
  values are the same.

- sparse:

  Boolean: whether a sparse matrix or not.

- type:

  oneMode or bipartite: whether the matrix refers to a one-mode or a
  bipartite (two-mode) network.

## Details

When part of a Siena data object, the covariate is assumed to be
associated with the node sets named in nodeSets of the Siena data
object. The name of the associated node sets will only be checked when
the Siena data object is created.

There is a `print` method for class "coDyadCovar".

## Value

Returns the covariate as an object of class "coDyadCovar", in which form
it can be used as an argument to
[`make_data_rsiena`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md).

## References

See <https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Ruth Ripley

## See also

[`as_covariate_rsiena`](https://stocnet.github.io/rsiena/reference/as_covariate_rsiena.md),
[`as_nodeset_rsiena`](https://stocnet.github.io/rsiena/reference/as_nodeset_rsiena.md)

## Examples

``` r
mydyadvar <- as_covariate_rsiena(s503, type="oneMode")
class(mydyadvar)
#> [1] "coDyadCovar"
```
