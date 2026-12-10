## Networks given as lists of sparse matrices. sienaDataCreate() stopped
## (base colSums and isSymmetric got the sparse matrices: the Matrix versions
## were not imported); checkImpossibleChanges() skipped sparse networks and
## checkZeroChanges() stopped for them (used for maximum likelihood).
library(RSiena)
library(Matrix)
toSparse <- function(x)
{
	i <- which(is.na(x) | x != 0, arr.ind = TRUE)
	sparseMatrix(i = i[, 1], j = i[, 2], x = x[i], dims = dim(x), repr = "T")
}
w <- list(s501, s502, s503)
dense <- sienaDataCreate(sienaDependent(array(unlist(w), dim = c(50, 50, 3))))
sparse <- sienaDataCreate(sienaDependent(lapply(w, toSparse)))
stopifnot(isTRUE(all.equal(attr(dense$depvars[[1]], "balmean"),
	attr(sparse$depvars[[1]], "balmean"))))

check <- function(w, imp, zero)
{
	d <- sienaDataCreate(sienaDependent(array(unlist(w), dim = c(50, 50, 3))))
	s <- sienaDataCreate(sienaDependent(lapply(w, toSparse)))
	stopifnot(RSiena:::checkImpossibleChanges(d) == imp,
		RSiena:::checkImpossibleChanges(s) == imp,
		RSiena:::checkZeroChanges(d) == zero,
		RSiena:::checkZeroChanges(s) == zero)
}
check(w, 0, 0)
## structural zero, then a tie
v <- w; v[[1]][1, 2] <- 10; v[[2]][1, 2] <- 1
check(v, 1, 0)
## structural one, then no tie
v <- w; v[[1]][1, 2] <- 11; v[[2]][1, 2] <- 0
check(v, 2, 0)
## structural zero, missing, tie
v <- w; v[[1]][1, 2] <- 10; v[[2]][1, 2] <- NA; v[[3]][1, 2] <- 1
check(v, 10, 0)
## no change in the second period (a structural one counts as a tie)
v <- w; v[[3]] <- v[[2]]; v[[3]][v[[2]] == 1][1] <- 11
check(v, 0, 1)
## behavior variable: no impossible changes, a change in each period
db <- sienaDataCreate(sienaDependent(s50a, type = "behavior"))
stopifnot(RSiena:::checkImpossibleChanges(db) == 0,
	RSiena:::checkZeroChanges(db) == 0)

## the same estimates for sparse and dense data
alg <- sienaAlgorithmCreate(projname = NULL, n3 = 50, nsub = 1, seed = 1)
e1 <- getEffects(dense)
e2 <- getEffects(sparse)
f1 <- siena07(alg, data = dense, effects = e1, batch = TRUE, silent = TRUE)
f2 <- siena07(alg, data = sparse, effects = e2, batch = TRUE, silent = TRUE)
stopifnot(isTRUE(all.equal(f1$theta, f2$theta)))

## Structural zeros of a sparse two-mode network were not structural in the
## C++ data (the edge list of structural values had value 0, not 1), so the
## simulations changed them.
set.seed(1)
wb <- array(rbinom(30 * 12 * 3, 1, 0.2), dim = c(30, 12, 3))
for (k in 2:3)
{
	wb[, , k] <- abs(wb[, , k - 1] - matrix(rbinom(30 * 12, 1, 0.15), 30, 12))
}
wb[1:10, 1:4, ] <- 10
bip <- sienaDependent(lapply(1:3, function(k) toSparse(wb[, , k])),
	type = "bipartite", nodeSet = c("A", "E"))
db <- sienaDataCreate(net = bip,
	nodeSets = list(sienaNodeSet(30, "A"), sienaNodeSet(12, "E")))
algb <- sienaAlgorithmCreate(simOnly = TRUE, nsub = 0, n3 = 10, seed = 3,
	projname = NULL)
sb <- siena07(algb, data = db, effects = getEffects(db), batch = TRUE,
	silent = TRUE, returnDeps = TRUE)
stopifnot(all(sapply(sb$sims, function(s)
{
	e <- s[[1]][[1]][[1]]
	!any(e[, 1] <= 10 & e[, 2] <= 4)
})))

## A sparse dyadic covariate with one entry left off the diagonal stopped
## with "incorrect number of dimensions".
dc <- coDyadCovar(spMatrix(50, 50, i = c(1, 2), j = c(1, 3), x = c(5, 1)),
	sparse = TRUE)
ddc <- sienaDataCreate(sienaDependent(lapply(w, toSparse)), dc)
edc <- includeEffects(getEffects(ddc), X, interaction1 = "dc")
fdc <- siena07(algb, data = ddc, effects = edc, batch = TRUE, silent = TRUE)
