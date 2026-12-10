## sienaGOF() and its auxiliary functions
library(RSiena)

## TriadCensus for a directed cycle (all actors have two neighbors): the
## neighbors became a matrix, and the census was wrong.
n <- 6
cyc <- matrix(0, n, n)
for (k in 1:n) cyc[k, k %% n + 1] <- 1
dat <- sienaGroupCreate(list(sienaDataCreate(net = sienaDependent(array(
	c(cyc, cyc), dim = c(n, n, 2)), allowOnly = FALSE))), singleOK = TRUE)
tc <- TriadCensus(NULL, dat, NULL, 1, "Data1", "net")
stopifnot(tc[["003"]] == 2, tc[["012"]] == 12, tc[["021C"]] == 6,
	sum(tc) == choose(n, 3))

d <- sienaDataCreate(friendship = sienaDependent(array(c(s501, s502, s503),
	dim = c(50, 50, 3))))
e <- getEffects(d)
e <- setEffect(e, transTrip, verbose = FALSE)
e <- setEffect(e, cycle3, fix = TRUE, test = TRUE, verbose = FALSE)
alg <- sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 60, nsub = 1,
	n2start = 20)
ans <- siena07(alg, data = d, effects = e, returnDeps = TRUE, batch = TRUE,
	silent = TRUE)

## one period other than the first stopped: "subscript out of bounds"
g2 <- sienaGOF(ans, OutdegreeDistribution, varName = "friendship", period = 2)
stopifnot(g2[[1]]$p >= 0, g2[[1]]$p <= 1)

## an auxiliary function written in the call stopped: "the condition has
## length > 1"; with one statistic and a score test, too
g3 <- sienaGOF(ans, function(i, data, sims, period, groupName, varName)
	{
		x <- OutdegreeDistribution(i, data, sims, period, groupName, varName)
		x[3]
	}, varName = "friendship", tested = NULL)
stopifnot(length(attr(g3, "joinedOneStepMahalanobisDistances")) == 1)

## descriptives with a key for all statistics, when one is not shown
g <- sienaGOF(ans, OutdegreeDistribution, varName = "friendship",
	levls = c(0:3, 49))
v <- descriptives(g, key = paste0("deg", c(0:3, 49)))
stopifnot(!("deg49" %in% colnames(v)), "deg1" %in% colnames(v))