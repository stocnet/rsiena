## sparseMatrixExtraction keeps the missing and structural values of the last
## variable and period; it must not use them for other data with the same
## variable name and period.
library(RSiena)

w2 <- s502
w2[30, 31] <- NA
expected <- function(w1)
{
	e <- w2
	e[is.na(w1) | is.na(w2)] <- 0
	diag(e) <- 0
	e
}
extract <- function(dat)
{
	as.matrix(RSiena:::sparseMatrixExtraction(NULL, list(Data1 = dat), NULL,
		1, "Data1", "friends"))
}

w1a <- s501
w1a[1:3, 4:6] <- NA
friends <- as_dependent_rsiena(array(c(w1a, w2), dim = c(50, 50, 2)))
dataA <- make_data_rsiena(friends)
w1b <- s501
w1b[10:12, 4:6] <- NA
friends <- as_dependent_rsiena(array(c(w1b, w2), dim = c(50, 50, 2)))
dataB <- make_data_rsiena(friends)

stopifnot(all(extract(dataA) == expected(w1a)))
stopifnot(all(extract(dataB) == expected(w1b)))
stopifnot(all(extract(dataA) == expected(w1a)))
