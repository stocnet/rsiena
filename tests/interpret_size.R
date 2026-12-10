## interpret_size() for a sienaFit and for a sienaEffects object with theta
library(RSiena)
mynet <- sienaDependent(array(c(s502, s503), dim = c(50, 50, 2)))
mydata <- sienaDataCreate(mynet)
myeff <- getEffects(mydata)
myeff <- setEffect(myeff, transTrip, verbose = FALSE)
myeff <- setEffect(myeff, inPop, fix = TRUE, initialValue = 0.1,
	verbose = FALSE)
alg <- sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 50, nsub = 1,
	n2start = 10, silent = TRUE)
ans <- siena07(alg, data = mydata, effects = myeff, batch = TRUE,
	silent = TRUE)
RI <- interpret_size(ans, data = mydata)
## the method for effects objects stopped ("ans is not a legitimate Siena fit
## object"); with the estimates it gives the same sizes
RI2 <- interpret_size(myeff, data = mydata, theta = ans$theta)
stopifnot(all.equal(RI$mynet$expectedRI, RI2$mynet$expectedRI),
	all.equal(RI$theta, RI2$theta))
## the semi-standardized parameter of the fixed effect is NA: the standard
## errors were taken from theta
out <- capture.output(print(RI))
semi <- out[grep("Semi-standardized", out) + 1 + 1:4]
stopifnot(grepl("NA", semi[grep("indegree - popularity", semi)]),
	!grepl("NA", semi[grep("transitive triplets", semi)]))
## plot with actors given as numbers, and the graphical parameters restored
pdf(NULL)
before <- par("mar")
plot(RI, actors = c(1, 3, 5))
stopifnot(identical(par("mar"), before))
dev.off()