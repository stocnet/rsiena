# Function to create a Siena data object

Creates a Siena data object from input dependent variables (networks and
possibly behavioural variables), covariates, and composition change
objects.  
The functions `make_data_rsiena` and `sienaDataCreate` are identical.
The first name is preferred, the other is kept for backward
compatibility.

## Usage

``` r
make_data_rsiena(..., nodeSets=NULL)

sienaDataCreate(..., nodeSets=NULL, getDocumentation=FALSE)
```

## Arguments

- ...:

  objects of class
  [`sienaDependent`](https://stocnet.github.io/rsiena/reference/as_dependent_rsiena.md),
  [`coCovar`](https://stocnet.github.io/rsiena/reference/coCovar.md),
  [`varCovar`](https://stocnet.github.io/rsiena/reference/varCovar.md),
  [`coDyadCovar`](https://stocnet.github.io/rsiena/reference/coDyadCovar.md),
  [`varDyadCovar`](https://stocnet.github.io/rsiena/reference/varDyadCovar.md),
  and/or
  [`sienaCompositionChange`](https://stocnet.github.io/rsiena/reference/as_composition_siena.md);
  or a list of such objects, of which the first element must not be a
  [`sienaCompositionChange`](https://stocnet.github.io/rsiena/reference/as_composition_siena.md)
  object. There should be at least one
  [`sienaDependent`](https://stocnet.github.io/rsiena/reference/as_dependent_rsiena.md)
  object.  
  If there are one-mode as well as two-mode dependent networks, the
  one-mode networks should be mentioned first.

- nodeSets:

  list of Siena node sets. Default is the single node set named
  `Actors`, length equal to the number of rows in the first object of
  class `sienaDependent`. If the entire data set contains more than one
  node set, then the node sets must have been specified in the creation
  of all data objects mentioned in ....

- getDocumentation:

  Flag to allow documentation of internal functions, not for use by
  users.

## Details

The function checks that the objects fit, that there is at least one
dependent variable, and adds various attributes to each variable
describing the data. If there is more than one nodeSet they must all be
specified.  
Function
[`write_report`](https://stocnet.github.io/rsiena/reference/print01Report.md)
will give a basic description of the data object and is a check useful,
e.g., for diagnosing problems.

## Value

An object of class `sienadata` which is designed to be used in a siena
model fit by
[`siena`](https://stocnet.github.io/rsiena/reference/siena.md).  
In `RSiena` versions prior to 1.6, the class name was `siena`.  
The components of the object are:

- nodeSets:

  List of node sets involved

- observations:

  Integer indicating number of waves of data

- depvars:

  List of networks and behavior variables

- cCovars:

  List of constant covariates

- vCovars:

  List of changing covariates

- dycCovars:

  List of constant dyadic covariates

- dyvCovars:

  List of changing dyadic covariates

- compositionChange:

  List of composition change objects corresponding to the node sets

## References

See <https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Ruth Ripley

## See also

[`as_dependent_rsiena`](https://stocnet.github.io/rsiena/reference/as_dependent_rsiena.md),
[`as_covariate_rsiena`](https://stocnet.github.io/rsiena/reference/as_covariate_rsiena.md),
[`as_nodeset_rsiena`](https://stocnet.github.io/rsiena/reference/as_nodeset_rsiena.md),  
[`as_composition_rsiena`](https://stocnet.github.io/rsiena/reference/as_composition_siena.md),
[`make_group_rsiena`](https://stocnet.github.io/rsiena/reference/make_group_rsiena.md),
[`make_constraint.sienadata`](https://stocnet.github.io/rsiena/reference/make_constraint.md),  
[`write_report`](https://stocnet.github.io/rsiena/reference/print01Report.md)

## Examples

``` r
mynet <- as_dependent_rsiena(array(c(s501, s502, s503), dim=c(50, 50, 3)))
mybeh <- as_dependent_rsiena(s50a, type="behavior")
mydata <- make_data_rsiena(mynet, mybeh)
# This gives the same result as
mydata <- make_data_rsiena(list(mynet, mybeh))
## And for a two-mode network
mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)), 
                              nodeSet="senders")
senders <- as_nodeset_rsiena(50, nodeSetName="senders")
receivers <- as_nodeset_rsiena(30, nodeSetName="receivers")
mynet2 <- as_dependent_rsiena(
            array(c(s501[,1:30], s502[,1:30]), dim=c(50, 30, 2)),
            nodeSet=c("senders", "receivers"))
(mydata <- make_data_rsiena(mynet1, mynet2, nodeSets=list(senders, receivers)))
#> Dependent variables:  mynet1, mynet2 
#> Number of observations: 2 
#> 
#> Nodesets                senders       receivers 
#> Number of nodes              50              30 
#> 
#> Dependent variable mynet1     
#> Type               oneMode    
#> Observations       2          
#> Nodeset            senders    
#> Densities          0.046 0.047
#> 
#> Dependent variable mynet2     
#> Type               bipartite  
#> Observations       2          
#> First nodeset      senders    
#> Second nodeset     receivers  
#> Densities          0.045 0.043
#> 
if (FALSE) { # \dontrun{
write_report(mydata, modelname = "mydescription")
} # }
```
