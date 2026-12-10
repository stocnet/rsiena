## test_parameter(): method = "all", tested = "all", logical tested
library(RSiena)
d <- sienaDataCreate(friendship = sienaDependent(array(c(s501, s502),
	dim = c(50, 50, 2))))
eff <- getEffects(d)
eff <- setEffect(eff, transTrip, verbose = FALSE)
eff <- setEffect(eff, cycle3, fix = TRUE, test = TRUE, verbose = FALSE)
alg <- sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 100, nsub = 1,
	n2start = 10, silent = TRUE)
ans <- siena07(alg, data = d, effects = eff, batch = TRUE, silent = TRUE)
## the estimated parameters: 1:3 (cycle3 is fixed)
ref <- test_parameter(ans, tested = 1:3)
## method = "all" is documented; it stopped
a1 <- test_parameter(ans, method = "all")
## tested = "all" stopped ("not a number")
a2 <- test_parameter(ans, tested = "all")
## a logical vector was taken as numbers
a3 <- test_parameter(ans, tested = c(TRUE, TRUE, TRUE, FALSE))
stopifnot(all.equal(a1$chisquare, ref$chisquare),
	all.equal(a2$chisquare, ref$chisquare),
	all.equal(a3$chisquare, ref$chisquare), a1$df == 3)
## score test, with one-step estimates in the print
sc <- test_parameter(ans, method = "score", onestep = TRUE)
out <- capture.output(print(sc))
stopifnot(sc$df == 1, any(grepl("One-step", out)), length(sc$onestepests) == 4)
## same
s <- test_parameter(ans, method = "same", tested = 2, tested2 = 3)
stopifnot(s$df == 1)