## covariate creation and make_constraint
library(RSiena)
library(Matrix)
set.seed(1)
m <- matrix(rnorm(100), 10)
## coDyadCovar with one node set stopped ("missing value where TRUE/FALSE
## needed"); varDyadCovar accepted it
cd <- coDyadCovar(m, nodeSets = "Actors")
stopifnot(identical(attr(cd, "nodeSet"), c("Actors", "Actors")),
	attr(cd, "type") == "oneMode")
## as_covariate_rsiena: a list of non-square sparse matrices was accepted as
## a one-mode covariate; a list of one bipartite matrix stopped
sp <- as(Matrix(matrix(1, 10, 12), sparse = TRUE), "TsparseMatrix")
r <- tryCatch(as_covariate_rsiena(list(sp, sp), type = "oneMode"),
	error = function(e) conditionMessage(e))
stopifnot(is.character(r), grepl("square", r))
v <- as_covariate_rsiena(list(sp), type = "bipartite", nodeSet = c("A", "B"))
stopifnot(inherits(v, "varDyadCovar"))
## composition change, from a list and from lines of a file
cc1 <- sienaCompositionChange(list(c(1, 2), 1.5), option = 2)
cc2 <- sienaCompositionChangeFromFile(fileobj = c("1 2", " 1.5"), option = 2)
stopifnot(identical(unclass(cc1), unclass(cc2)), attr(cc2, "ccOption") == 2)
## make_constraint by names
mynet1 <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
mynet2 <- sienaDependent(array(c(s502, s503), dim = c(50, 50, 2)))
d <- sienaDataCreate(mynet1, mynet2)
d2 <- make_constraint(d, mynet1, mynet2, type = "higher", value = TRUE)
stopifnot(attr(d2, "higher")["mynet1,mynet2"])