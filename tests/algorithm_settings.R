## set_algorithm_saom must store localML, which siena() takes from it
## (it was accepted but not stored, so localML = TRUE had no effect).
library(RSiena)
stopifnot(isTRUE(set_algorithm_saom(maxlike = TRUE, localML = TRUE)$localML))
stopifnot(identical(set_algorithm_saom()$localML, FALSE))
stopifnot(isTRUE(sienaAlgorithmCreate(maxlike = TRUE, localML = TRUE,
	projname = NULL)$localML))

## n1: the length of phase 1 (default NULL: 7 + 3p, at least 50 with dolby)
stopifnot(is.null(set_algorithm_saom()$n1))
stopifnot(identical(set_algorithm_saom(n1 = 80)$n1, 80L))
stopifnot(identical(sienaAlgorithmCreate(n1 = 80, projname = NULL,
	silent = TRUE)$n1, 80L))
stopifnot(inherits(try(set_algorithm_saom(n1 = 5), silent = TRUE),
	"try-error"))
stopifnot(inherits(try(set_algorithm_saom(n1 = 20.5), silent = TRUE),
	"try-error"))
mynet <- as_dependent_rsiena(array(c(s501, s502), dim = c(50, 50, 2)))
mydata <- make_data_rsiena(mynet)
myeff <- make_specification(mydata)
phase1Length <- function(n1)
{
	alg <- set_algorithm_saom(seed = 12, nsub = 1, n2start = 10, n3 = 20,
		n1 = n1)
	ans <- siena(mydata, effects = myeff, control_algo = alg,
		batch = TRUE, silent = TRUE)
	ans$nitPhase1
}
## 3 parameters: default 7 + 9 = 16, raised to 50 by dolby
stopifnot(phase1Length(NULL) == 50)
stopifnot(phase1Length(120) == 120)
