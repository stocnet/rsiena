## test_time(): fixed and excluded effects with unconditional estimation
library(RSiena)
d <- sienaDataCreate(friendship = sienaDependent(array(c(s501, s502, s503),
	dim = c(50, 50, 3))))
eff <- getEffects(d)
eff <- setEffect(eff, transTrip, verbose = FALSE)
eff <- setEffect(eff, cycle3, fix = TRUE, verbose = FALSE)
eff <- setEffect(eff, inPop, verbose = FALSE)
alg <- sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 100, nsub = 2,
	n2start = 20, silent = TRUE, cond = FALSE)
myfit <- siena07(alg, data = d, effects = eff, batch = TRUE, silent = TRUE)
## effects 1, 2 are the rates, 6 is the fixed cycle3, 7 is inPop
tt <- test_time(myfit, excludedEffects = 7)
## the fixed effect was tested, and the excluded one too (the numbers were
## used as rows among the estimated effects)
stopifnot(is.na(tt$EffectTest["3-cycles", "chi-sq."]),
	is.na(tt$EffectTest["indegree - popularity", "chi-sq."]),
	!is.na(tt$EffectTest["reciprocity", "chi-sq."]),
	identical(tt$RequestedExclusions, c(FALSE, FALSE, FALSE, TRUE, TRUE)))
## the name of the fit (was "x")
stopifnot(tt$sienaFitName == "myfit")
out <- capture.output(summary(tt))
stopifnot(any(grepl("myfit", out)))