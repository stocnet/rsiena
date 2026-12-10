## multi_siena (fromBayes): a nonpositive diagonal element of the derivative
## matrix of a non-rate parameter is replaced by the global value in its own
## row and column; the positions among the non-rate parameters were used as
## rows and columns, so that the rows and columns of the rate parameters
## were set to 0.
library(RSiena)
## no report file, as siena07 with projname = NULL
RSiena:::Report(openfiles = TRUE, type = "n", silent = TRUE)
dfra <- matrix(0.1, 4, 4)
diag(dfra) <- c(2, 3, 5, -1)
z <- list(FinDiff.method = TRUE, sdf = list(t(dfra)), pp = 4,
	fixed = rep(FALSE, 4), gmm = FALSE,
	effects = data.frame(basicRate = c(TRUE, TRUE, FALSE, FALSE)))
x <- list(maxlike = FALSE, fromBayes = TRUE, ddfra = c(0.7, 0.9))
res <- RSiena:::CalculateDerivative(z, x)$dfra
stopifnot(all(diag(res) == c(2, 3, 5, 0.9)),
	all(res[4, -4] == 0), all(res[-4, 4] == 0),
	all(res[1:3, 1:3][row(res[1:3, 1:3]) != col(res[1:3, 1:3])] == 0.1))