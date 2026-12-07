\name{smallNetworks}
\alias{smallNetworks}
\docType{data}
\title{Network data: list of generated small networks.
}
\description{
A list of 51 small networks of 5 actors.
The first is meant as the initial network; the next 50 were 
generated with a model including reciprocity and increasing values
of the transitive triplets parameter.
}
\format{
 A list of 51 adjacency matrices.
}
\author{Tom Snijders}
\seealso{\code{\link{multi_siena}}}
\examples{
length(smallNetworks)
smallNetworks[[1]]
# some descriptives
totalTies <- sapply(smallNetworks, sum)
distances <- sapply(smallNetworks, function(x){sum(abs(x-smallNetworks[[1]]))})
table(totalTies, distances)
}
\keyword{datasets}
