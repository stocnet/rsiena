## The data part of the output file of siena07() (DataReport).
library(RSiena)

owd <- setwd(tempdir())
net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
mydata <- sienaDataCreate(net = net,
	drink = sienaDependent(s50a, type = "behavior"))
quick <- function(projname, data, ...)
{
	alg <- sienaAlgorithmCreate(projname = projname, seed = 1, n3 = 10,
		nsub = 0, simOnly = TRUE, silent = TRUE, ...)
	siena07(alg, data = data, effects = getEffects(data), batch = TRUE,
		silent = TRUE)
	# (under R CMD check the project name is a temporary file)
	out <- readLines(paste0(alg$projname, ".txt"))
	unlink(paste0(alg$projname, ".txt"))
	out
}

## Unconditional: the "." was on a line of its own.
out <- quick("dr1", mydata)
stopifnot(any(out == "Estimation method: unconditional moment estimation."))

## Conditional: only the distances of the conditioning variable (the
## network: 115 and 106), each period once; this listed those of the
## behavior variable too, and the periods once per variable.
out <- quick("dr2", mydata, cond = TRUE)
dline <- grep("^distance :", out, value = TRUE)
pline <- grep("^period   :", out, value = TRUE)
stopifnot(identical(as.numeric(strsplit(sub("\\.$", "",
	sub("^distance :", "", dline)), " +")[[1]][-1]), c(115, 106)))
stopifnot(identical(as.numeric(strsplit(sub("^period   :", "", pline),
	" +")[[1]][-1]), c(1, 2)))

## Two groups: the distances of both groups (this showed the first only).
g <- sienaGroupCreate(list(mydata, mydata))
out <- quick("dr3", g, cond = TRUE)
dline <- grep("^distance :", out, value = TRUE)
stopifnot(identical(as.numeric(strsplit(sub("\\.$", "",
	sub("^distance :", "", dline)), " +")[[1]][-1]), c(115, 106, 115, 106)))

## MaxDegree is checked against the observed outdegrees of all groups
## (this looked at the first group only).
dense <- s501; dense[1, -1] <- 1
g2 <- sienaGroupCreate(list(mydata, sienaDataCreate(
	net = sienaDependent(array(c(dense, s502, s503), dim = c(50, 50, 3))),
	drink = sienaDependent(s50a, type = "behavior"))))
res <- tryCatch(quick("dr4", g2, MaxDegree = c(net = 10)),
	error = function(e) conditionMessage(e))
stopifnot(is.character(res), grepl("MaxDegree", res))
setwd(owd)