## sienaDataCreate() and sienaGroupCreate()
library(RSiena)
set.seed(11)
net <- function(m)
{
	a <- array(rbinom(m * m * 3, 1, 0.1), dim = c(m, m, 3))
	for (k in 1:3) diag(a[, , k]) <- 0
	sienaDependent(a)
}
n1 <- net(20)
n2 <- net(25)
x1 <- varCovar(matrix(rnorm(40), 20, 2))
y1 <- varCovar(matrix(10 + 5 * rnorm(40), 20, 2))
x2 <- varCovar(matrix(rnorm(50), 25, 2))
y2 <- varCovar(matrix(10 + 5 * rnorm(50), 25, 2))

## The group attributes of a changing covariate do not depend on the order
## in which the covariates are given (the similarity was computed for the
## covariate at the same position in each group).
g1 <- sienaGroupCreate(list(sienaDataCreate(net = n1, x = x1, y = y1),
	sienaDataCreate(net = n2, x = x2, y = y2)))
g2 <- sienaGroupCreate(list(sienaDataCreate(net = n1, x = x1, y = y1),
	sienaDataCreate(net = n2, y = y2, x = x2)))
stopifnot(all.equal(attr(g1, "vCovarSim")[c("x", "y")],
	attr(g2, "vCovarSim")[c("x", "y")]))
## poszvar of a behavior variable was removed in groups
beh <- function(m) sienaDependent(matrix(sample(1:3, 3 * m, TRUE), m, 3),
	type = "behavior")
g3 <- sienaGroupCreate(list(sienaDataCreate(net = n1, b = beh(20)),
	sienaDataCreate(net = n2, b = beh(25))))
stopifnot(isTRUE(attr(g3$Data2$depvars$b, "poszvar")))

## the similarity mean, against a direct computation
v <- c(1, 4, NA, 2, 2, 5)
r <- range(v, na.rm = TRUE)
w <- v[!is.na(v)]
sims <- outer(w, w, function(a, b) 1 - abs(a - b) / diff(r))
diag(sims) <- NA
stopifnot(all.equal(RSiena:::rangeAndSimilarity(v)$simMean,
	mean(sims, na.rm = TRUE)))

## A bipartite network without ties in one wave: 0 ties, not NA.
bp <- array(rbinom(30 * 10 * 3, 1, 0.2), dim = c(30, 10, 3))
bp[, , 2] <- 0
bip <- sienaDataCreate(bip = sienaDependent(bp, type = "bipartite",
	nodeSet = c("A", "B"), allowOnly = FALSE),
	nodeSets = list(sienaNodeSet(30, "A"), sienaNodeSet(10, "B")))
stopifnot(attr(bip$depvars$bip, "ones")[2] == 0,
	!is.na(attr(bip$depvars$bip, "averageOutDegree")))

## an unknown node set stops with a clear message
msg <- tryCatch(sienaDataCreate(sienaDependent(bp[, , 1:2], type = "bipartite",
	nodeSet = c("A", "C")), nodeSets = list(sienaNodeSet(30, "A"),
	sienaNodeSet(10, "B"))), error = conditionMessage)
stopifnot(grepl("node set C not found", msg))