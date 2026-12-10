## interpret_size_dynamics()
library(RSiena)
mynet <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
mybeh <- sienaDependent(s50a[, 1:2], type = "behavior")
mydata <- sienaDataCreate(mynet, mybeh)
myeff <- getEffects(mydata)
myeff <- setEffect(myeff, transTrip, verbose = FALSE)
alg <- sienaAlgorithmCreate(projname = NULL, seed = 2, n3 = 20, nsub = 1,
	n2start = 10, silent = TRUE)
ans <- siena07(alg, data = mydata, effects = myeff, batch = TRUE,
	silent = TRUE)

## no depvar: the first variable, with a warning (depvar stayed NULL)
w <- NULL
d1 <- withCallingHandlers(interpret_size_dynamics(mydata, ans = ans, n3 = 10,
		intervalsPerPeriod = 4, seed = 5),
	warning = function(cond)
	{
		w <<- c(w, conditionMessage(cond))
		invokeRestart("muffleWarning")
	})
stopifnot(d1$dependentVariable == "mynet", length(w) == 1)

## the relative importances of a ministep sum to 1, and so do their means
## over the ministeps of an interval (the table of an interval was not
## emptied, and divided by its number of columns)
v <- as.matrix(d1$intervalValues[[1]])
stopifnot(ncol(v) == 4, all(abs(colSums(v) - 1) < 1e-8))

## seed is used (it was stored where siena07 does not look)
d2 <- suppressWarnings(interpret_size_dynamics(mydata, ans = ans, n3 = 10,
	intervalsPerPeriod = 4, seed = 5))
stopifnot(identical(d1$intervalValues, d2$intervalValues))

## summary() stopped (x not defined); plot with the static sizes
s <- capture.output(print(summary(d1)))
stopifnot(any(grepl("Relative importance", s)))
RI <- interpret_size(ans, data = mydata)
pdf(NULL)
w <- NULL
withCallingHandlers(plot(d1, staticRI = RI), warning = function(cond)
	{
		w <<- c(w, conditionMessage(cond))
		invokeRestart("muffleWarning")
	})
dev.off()
stopifnot(is.null(w))