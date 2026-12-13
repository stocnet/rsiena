\name{combi_sienaFit}
\alias{combi_sienaFit}
\alias{combi.sienaFit}
\alias{print.combi_sienaFit}
\title{Present several fitted Stochastic Actor-oriented models}
\description{
    Function \code{combi_sienaFit} presents results of  several
    \code{\link{sienaFit}} objects next to each other.\cr
   It is accompanied by a method to print the result.
}

\usage{
   combi_sienaFit(anslist, sig=TRUE, shortenNames=FALSE)
   \method{print}{combi_sienaFit}(x, d=3, tf=TRUE, ...)
}
\arguments{
  \item{anslist}{List of  \code{\link{sienaFit}} objects, produced by
    calls to \code{\link{siena}}.}
  \item{sig}{Logical: should symbols (daggers and asterisks) be added 
    to indicate significance levels for the parameter estimates?}
  \item{shortenNames}{Logical. Should the effect names
    be shortened?}
  \item{x}{A \code{data.frame} of class \code{combi_sienaFit}.}
  \item{d}{The number of decimal places to be used in 
           \code{print.combi_sienaFit}.}
  \item{tf}{Logical: "theta first", should the columns of 
    the printed \code{x} be ordered
    such that the theta estimates (parameters) come first?}
 \item{...}{Optional arguments to the \code{print.data.frame} method.}

}
\details{
   Function \code{combi_sienaFit} requires input of a list
   of \code{\link{sienaFit}} objects.
   It produces a \code{data.frame} containing the estimates and standard errors
   for the \code{\link{sienaFit}} objects in the list,
   and if \code{sig=TRUE}, also the significance symbols.\cr
   It can combine results with different model specifications,
   and then gives the value \code{-9} for the estimates and standard errors
   of effects that are not included in the \code{\link{sienaFit}} object;
   this to distinguish them from \code{NA}, which is given for effects
   that are included but with \code{fix=TRUE, test=TRUE}.\cr
   Results of \code{combi_sienaFit} are of class \code{combi_sienaFit}.\cr
   The function \code{print.combi_sienaFit} can be used
   to print the result,
   and will give blank spaces for the \code{-9} values.
   Requesting \code{shortenNames=TRUE} will give ugly but shorter effect names.
}

\value{
  A \code{data.frame} of class \code{combi_sienaFit}.\cr
  Further see \code{details} above.
}

\references{
  \url{https://www.stats.ox.ac.uk/~snijders/siena/}
}
\author{Tom Snijders}
\seealso{\code{\link{siena}}, \code{\link{meta_siena}}}

\examples{
mynet1 <- as_dependent_rsiena(array(c(s501, s502), dim=c(50, 50, 2)))
mynet2 <- as_dependent_rsiena(array(c(s502, s503), dim=c(50, 50, 2)))
mydata1 <- make_data_rsiena(friends=mynet1)
mydata2 <- make_data_rsiena(friends=mynet2)
myeff1 <- make_specification(mydata1)
myeff2 <- make_specification(mydata2)
myeff1 <- set_effect(myeff1, list(outAct, inPop))
myeff2 <- set_effect(myeff2, list(outAct, inPop))
myalgo <- set_algorithm_saom(nsub=2, n3=100, seed=126)
# nsub=2, n3=100 is used here for having a brief computation, not for practice.
(ans20 <- siena(mydata2, effects=myeff2, control_algo=myalgo,
                                            silent=TRUE, batch=TRUE))
myeff2 <- set_effect(myeff2, reciAct)
(ans1 <- siena(mydata1, effects=myeff1, control_algo=myalgo,
                                            silent=TRUE, batch=TRUE))
(ans2 <- siena(mydata2, effects=myeff2, control_algo=myalgo,
                                            silent=TRUE, batch=TRUE))
# For the two data sets, combine three models:
comb <- combi_sienaFit(list(ans1, ans20, ans2))
comb
print(comb, tf=FALSE)
}
\keyword{models}
\keyword{methods}
