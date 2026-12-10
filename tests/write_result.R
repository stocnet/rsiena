## write_result() names the object in the table and the message
library(RSiena)
d <- sienaDataCreate(friendship = sienaDependent(array(c(s501, s502),
	dim = c(50, 50, 2))))
alg <- sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 50, nsub = 1,
	n2start = 10, silent = TRUE)
myfit <- siena07(alg, data = d, effects = getEffects(d), batch = TRUE,
	silent = TRUE)
owd <- setwd(tempdir())
msg <- character(0)
withCallingHandlers(write_result(myfit, sig = TRUE),
	message = function(m)
	{
		msg <<- c(msg, conditionMessage(m))
		invokeRestart("muffleMessage")
	})
tab <- readLines("myfit.tex")
setwd(owd)
## these said "x"
stopifnot(grepl("object myfit", tab[1]), any(grepl("Results for myfit", msg)))