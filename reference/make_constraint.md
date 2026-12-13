# Function to change the values of the constraints between networks

This function allows the user to change the constraints of "higher",
"disjoint" and "atLeastOne" for a specified pair of networks in a Siena
data object.  
The functions `make_constraint` and `sienaDataConstraint` are identical.
The first name is preferred, the other is kept for backward
compatibility.  
The functions `make_constraint` and `sienaDataConstraint` are identical.
The first name is preferred, the other is kept for backward
compatibility.

## Usage

``` r
# S3 method for class 'sienadata'
make_constraint(x, net1, net2, type, value = FALSE, ...)
# S3 method for class 'sienaGroup'
make_constraint(x, net1, net2, type, value = FALSE, ...)

sienaDataConstraint(x, net1, net2, type, value = FALSE)
```

## Arguments

- x:

  `sienadata` object or a `sienaGroup` object

- net1:

  name of first network

- net2:

  name of second network

- type:

  one of "higher", "disjoint", "atleastOne".

- value:

  Boolean giving the value.

- ...:

  Additional arguments, not used now.

## Details

The value of the appropriate attribute is set to the value requested.
Note that, for `value=TRUE`, the correspondence of this value to the
data is not checked.

## Value

Updated `sienadata` object.

## References

See <https://www.stats.ox.ac.uk/~snijders/siena/>

## Author

Ruth Ripley

## See also

[`make_data_rsiena`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md),
[`make_group_rsiena`](https://stocnet.github.io/rsiena/reference/make_group_rsiena.md)

## Examples

``` r
nowFriends <- as_dependent_rsiena(
                array(c(s501, s502, s503), dim=c(50, 50, 3)))
ever <- array(c(s501, s502, s503), dim=c(50, 50, 3))
ever[,,2] <- pmax(ever[,,1], ever[,,2])
ever[,,3] <- pmax(ever[,,2], ever[,,3])
everFriends <- as_dependent_rsiena(ever)
# Note: this data set serves to illustrate this function,
# but it is not an appropriate data set for estimation by siena07,
# because everFriends (for the three waves together) 
# depends deterministically on nowFriends (for the three waves together).
nowOrEver <- make_data_rsiena(nowFriends, everFriends)
#> For dependent variable everFriends, in some periods,
#> there are only increases, or only decreases.
#> This will be respected in the simulations. 
#> If this is not desired,
#>  use allowOnly=FALSE when creating the dependent variable.
#> Network everFriends is higher than network nowFriends.
#> This will be respected in the simulations. If this is not desired, change attribute 'higher'
#> by function make_constraint.
attr(nowOrEver, "higher")
#>   nowFriends,nowFriends  everFriends,nowFriends  nowFriends,everFriends 
#>                   FALSE                    TRUE                   FALSE 
#> everFriends,everFriends 
#>                   FALSE 
nowOrEver
#> Dependent variables:  nowFriends, everFriends 
#> Number of observations: 3 
#> 
#> Nodeset                  Actors 
#> Number of nodes              50 
#> 
#> Dependent variable nowFriends      
#> Type               oneMode         
#> Observations       3               
#> Nodeset            Actors          
#> Densities          0.046 0.047 0.05
#> 
#> Dependent variable everFriends     
#> Type               oneMode         
#> Observations       3               
#> Nodeset            Actors          
#> Densities          0.046 0.07 0.087
#> 
#> "uponly":  everFriends:    all periods
#> 
#> Network everFriends is higher than network nowFriends.
#> This will be respected in the simulations. 
#> If this is not desired, change attribute 'higher'.
nowOrEver.unconstrained <-
 make_constraint(nowOrEver, everFriends, nowFriends, "higher", FALSE)
nowOrEver.unconstrained
#> Dependent variables:  nowFriends, everFriends 
#> Number of observations: 3 
#> 
#> Nodeset                  Actors 
#> Number of nodes              50 
#> 
#> Dependent variable nowFriends      
#> Type               oneMode         
#> Observations       3               
#> Nodeset            Actors          
#> Densities          0.046 0.047 0.05
#> 
#> Dependent variable everFriends     
#> Type               oneMode         
#> Observations       3               
#> Nodeset            Actors          
#> Densities          0.046 0.07 0.087
#> 
#> "uponly":  everFriends:    all periods
attr(nowOrEver.unconstrained, "higher")
#>   nowFriends,nowFriends  everFriends,nowFriends  nowFriends,everFriends 
#>                   FALSE                   FALSE                   FALSE 
#> everFriends,everFriends 
#>                   FALSE 
```
