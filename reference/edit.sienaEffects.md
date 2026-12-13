# Allow editing of a sienaEffects object if a gui is available.

Interactive editor for an effects object. A wrapper to edit.data.frame.

## Usage

``` r
# S3 method for class 'sienaEffects'
edit(name, ...)
```

## Arguments

- name:

  An object of class `sienaEffects`

- ...:

  For extra arguments (none used at present)

## Details

Will be invoked by `fix(name)` for an object of class `sienaEffects`.

## Value

The updated object. There is no backup copy, and the edits cannot be
undone.

## See also

[`make_specification`](https://stocnet.github.io/rsiena/reference/make_specification.md)

## References

See <https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Ruth Ripley

## Examples

``` r
mynet1 <- as_dependent_rsiena(array(c(s501, s502, s503), dim=c(50, 50, 3)))
mybeh <- as_dependent_rsiena(s50a, type="behavior")
mycovar <- as_covariate_rsiena(rnorm(50))
mydyadcovar <- as_covariate_rsiena(
                  matrix(as.numeric(rnorm(2500) > 2), nrow=50))
(mydata <- make_data_rsiena(mynet1, mybeh, mycovar, mydyadcovar))
#> Dependent variables:  mynet1, mybeh 
#> Number of observations: 3 
#> 
#> Nodeset                  Actors 
#> Number of nodes              50 
#> 
#> Dependent variable mynet1          
#> Type               oneMode         
#> Observations       3               
#> Nodeset            Actors          
#> Densities          0.046 0.047 0.05
#> 
#> Dependent variable mybeh   
#> Type               behavior
#> Observations       3       
#> Nodeset            Actors  
#> Range              1 - 5   
#> 
#> Constant covariates for node set < Actors > : 
#>    mycovar
#> 
#> Changing covariates for node set < Actors > : 
#>    mydyadcovar
#> 
myeff <- make_specification(mydata)
if (FALSE) { # \dontrun{
fix(myeff)
} # }
```
