## A cluster given by the user in siena07(cl = ) is left running.
library(RSiena)
library(parallel)

## the cluster before setwd: under R CMD check the workers read
## R_TESTS (startup.Rs) from the working directory
cl <- makeCluster(2)
owd <- setwd(tempdir())
mydata <- sienaDataCreate(net = sienaDependent(array(c(s501, s502, s503),
	dim = c(50, 50, 3))))
alg <- sienaAlgorithmCreate(projname = "usercl", seed = 1, n3 = 20, nsub = 1,
	n2start = 10, silent = TRUE)
ans <- siena07(alg, data = mydata, effects = getEffects(mydata), batch = TRUE,
	silent = TRUE, cl = cl)
## The old code stopped the cluster: clusterCall() then failed.
ok <- tryCatch(identical(unlist(clusterCall(cl, function() 1)), c(1, 1)),
	error = function(e) FALSE)
## siena() with cl: nbrNodes is the size of the cluster (it stayed 1, so
## one simulation per iteration)
ans2 <- siena(mydata, effects = getEffects(mydata),
	control_algo = set_algorithm_saom(seed = 1, n3 = 20, nsub = 1,
		n2start = 10),
	control_out = set_output_saom(outputName = "usercl2"),
	batch = TRUE, silent = TRUE, cl = cl)
stopCluster(cl)
stopifnot(ok, ans2$int == 2)
unlink("usercl2.txt")

## estimate_onestep() with one free parameter: the matrices were dropped to
## a number and a vector, and colMeans() stopped.
## (conditional estimation: two parameters, density and reciprocity)
step <- estimate_onestep(ans, fixed = c(TRUE, FALSE))
stopifnot(length(step) == 2, step[1] == ans$theta[1])
unlink("usercl.txt")
setwd(owd)