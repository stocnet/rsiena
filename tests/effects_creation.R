## getEffects() for two-mode networks.
library(RSiena)
library(Matrix)
set.seed(1)
b1 <- matrix(rbinom(50 * 20, 1, 0.1), 50, 20)
b2 <- b1
b2[sample(which(b1 == 0), 30)] <- 1
b2[sample(which(b1 == 1), 10)] <- 0
b3 <- b2
b3[sample(which(b2 == 0), 20)] <- 1 # in period 2 only new ties
na <- sienaNodeSet(50, "A")
nb <- sienaNodeSet(20, "B")

## WXX (dyadic covariate on the first node set) was offered only for
## constant dyadic covariates; with a changing covariate whose values are
## constant it has the same target.
w <- matrix(rbinom(2500, 1, 0.1), 50, 50)
bip <- sienaDependent(array(c(b1, b2, b3), c(50, 20, 3)), type = "bipartite",
	nodeSet = c("A", "B"), allowOnly = FALSE)
dc <- sienaDataCreate(bip, wc = coDyadCovar(w, nodeSets = c("A", "A")),
	nodeSets = list(na, nb))
dv <- sienaDataCreate(bip, wv = varDyadCovar(array(c(w, w), c(50, 50, 2)),
	nodeSets = c("A", "A")), nodeSets = list(na, nb))
ec <- includeEffects(getEffects(dc), WXX, interaction1 = "wc")
ev <- includeEffects(getEffects(dv), WXX, interaction1 = "wv")
stopifnot(sum(ev$shortName == "WXX" & ev$type == "eval") == 1)
tc <- RSiena:::getTargets(dc, ec)
tv <- RSiena:::getTargets(dv, ev)
stopifnot(isTRUE(all.equal(tc, tv)), any(tv[ev$shortName[ev$include] == "WXX", ] != 0))

## Starting values of a sparse two-mode network with a period without lost
## ties were NA (the table of changes lacked the value -1).
toSparse <- function(x)
{
	i <- which(is.na(x) | x != 0, arr.ind = TRUE)
	sparseMatrix(i = i[, 1], j = i[, 2], x = x[i], dims = dim(x), repr = "T")
}
ds <- sienaDataCreate(sienaDependent(lapply(list(b1, b2, b3), toSparse),
	type = "bipartite", nodeSet = c("A", "B"), allowOnly = FALSE),
	nodeSets = list(na, nb))
es <- getEffects(ds)
ed <- getEffects(dc)
stopifnot(!anyNA(es$initialValue[es$include]),
	isTRUE(all.equal(es$initialValue[es$include], ed$initialValue[ed$include])))

## print() of an effects object with GMoM statistics and one dependent
## variable ("undefined columns selected"), and of a selection of columns.
d1 <- sienaDataCreate(sienaDependent(array(c(s501, s502, s503),
	dim = c(50, 50, 3))))
g <- includeGMoMStatistics(getEffects(d1), realrecip)
out <- capture.output(print(g))
stopifnot(any(grepl("GMoM", out)))
out <- capture.output(print(g[g$include, c("shortName", "type")]))
stopifnot(any(grepl("realrecip", out)))

## update_theta() and siena07(prevAns=) with a fit from before the GMoM (no
## element gmm) stopped in if (!prevAns$gmm).
d0 <- sienaDataCreate(sienaDependent(array(c(s501, s502), dim = c(50, 50, 2))))
alg0 <- sienaAlgorithmCreate(nsub = 1, n3 = 10, seed = 1, projname = NULL)
f0 <- siena07(alg0, data = d0, effects = getEffects(d0), batch = TRUE,
	silent = TRUE)
f0$gmm <- NULL
e0 <- update_theta(getEffects(d0), f0)
stopifnot(isTRUE(all.equal(e0$initialValue[e0$include][-1], f0$theta)))

## GMoM with standardizeVar but without standardizeWithTruncation (a hidden
## option): phase 2 stopped with "object 'change' not found".
gnet <- as_dependent_rsiena(array(c(s501, s502, s503), dim = c(50, 50, 3)))
gbeh <- as_dependent_rsiena(s50a, type = "behavior")
gdata <- make_data_rsiena(gnet, gbeh)
geff <- suppressMessages(includeGMoMStatistics(make_specification(gdata),
	egoX_gmm, covar1 = "gbeh"))
galg <- sienaAlgorithmCreate(gmm = TRUE, n3 = 50, nsub = 1, seed = 1,
	projname = NULL)
galg$standardizeWithTruncation <- FALSE
gfit <- siena07(galg, data = gdata, effects = geff, batch = TRUE, silent = TRUE)
stopifnot(all(is.finite(gfit$theta)))
