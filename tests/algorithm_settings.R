## set_algorithm_saom must store localML, which siena() takes from it
## (it was accepted but not stored, so localML = TRUE had no effect).
library(RSiena)
stopifnot(isTRUE(set_algorithm_saom(maxlike = TRUE, localML = TRUE)$localML))
stopifnot(identical(set_algorithm_saom()$localML, FALSE))
stopifnot(isTRUE(sienaAlgorithmCreate(maxlike = TRUE, localML = TRUE,
	projname = NULL)$localML))
