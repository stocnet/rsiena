## sienaAlgorithmCreate() and set_model_saom()
library(RSiena)
## mult: the value, also for an expression or a variable of the calling
## function (were stored as a call and a symbol)
a <- sienaAlgorithmCreate(projname = NULL, mult = 2 * 3, silent = TRUE)
stopifnot(identical(a$mult, 6))
f <- function()
{
	m <- 3
	sienaAlgorithmCreate(projname = NULL, mult = m, silent = TRUE)$mult
}
stopifnot(identical(f(), 3))

## behModelType: invalid values are changed to 1, as the warning says
b <- suppressWarnings(sienaAlgorithmCreate(projname = NULL,
	behModelType = c(beh = 5), silent = TRUE))
stopifnot(identical(b$behModelType, c(beh = 1)))
m <- suppressWarnings(set_model_saom(behModelType = c(beh = 3)))
stopifnot(identical(m$behModelType, c(beh = 1)))

## MaxDegree = 0 means no maximum: no warning with maxlike
withCallingHandlers(sienaAlgorithmCreate(projname = NULL, maxlike = TRUE,
	MaxDegree = c(net = 0), silent = TRUE),
	warning = function(w) stop("unexpected warning: ", conditionMessage(w)))

## finite differences with maximum likelihood
stopifnot(inherits(try(set_algorithm_saom(maxlike = TRUE, findiff = TRUE),
	silent = TRUE), "try-error"))