## includeEffects() and setEffect()
library(RSiena)
d <- sienaDataCreate(friendship = sienaDependent(array(c(s501, s502, s503),
	dim = c(50, 50, 3))))
e <- getEffects(d)

## An argument of setEffect is not taken as a short name: the value 2 of
## parameter was reported as a short name not found.
w <- character(0)
e1 <- withCallingHandlers(suppressMessages(includeEffects(e, transTrip,
		parameter = 2)), warning = function(cond)
	{
		w <<- c(w, conditionMessage(cond))
		invokeRestart("muffleWarning")
	})
stopifnot(length(w) == 1, grepl("'parameter' has no effect", w),
	e1$include[e1$shortName == "transTrip" & e1$type == "eval"])

## type = "gmm" stops, also when no effect matches
msg <- tryCatch(includeEffects(e, nonsense, type = "gmm"),
	error = conditionMessage)
stopifnot(grepl("includeGMoMStatistics", msg))