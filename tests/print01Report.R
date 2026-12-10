## print01Report(): which variables are reported as having missing data.
library(RSiena)

owd <- setwd(tempdir())
## two networks: net1 without missings, net2 with missings only in the
## first observation
net2 <- array(c(s501, s502, s503), dim = c(50, 50, 3))
net2[1:3, 4:6, 1] <- NA
mydata <- sienaDataCreate(
	net1 = sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3))),
	net2 = sienaDependent(net2))
print01Report(mydata, modelname = "print01test")
report <- readLines("print01test.txt")
missLines <- grep("There are missing data for network variable", report,
	value = TRUE)
## The old code named net1 (the first network) instead of net2.
stopifnot(identical(missLines,
	"There are missing data for network variable net2."))
## The note on carrying missings forward is given once, for net2; the old
## code looked only at the last observation, which has no missings.
stopifnot(sum(grepl("carry missings forward", report)) == 1)

## write_report() with a long expression as data argument: deparse() gave
## several strings and the check for a pipe stopped.
stopifnot(length(deparse(quote(list(a = mydata,
	bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb = 1,
	ccccccccccccccccccccccccccccccccccccccccccccc = 2)[["a"]]))) > 1)
res <- tryCatch(suppressMessages(write_report(list(a = mydata,
	bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb = 1,
	ccccccccccccccccccccccccccccccccccccccccccccc = 2)[["a"]],
	outputName = "print01test2")), error = function(e) e)
stopifnot(!inherits(res, "error"))
## write_report() in a pipe with outputName given: the old code stopped
## with "Cannot auto-generate filename from piped data. Please provide
## filename explicitly." although it was provided.
res <- tryCatch(suppressMessages(eval(parse(text =
	'mydata |> write_report(outputName = "print01test3")'))),
	error = function(e) e)
stopifnot(!inherits(res, "error"))

## Symmetric network, two groups: the number of edges of the first group
## was halved once more for the second group.
symm <- function(m) 1 * ((m + t(m)) > 0)
sdat <- sienaDataCreate(net = sienaDependent(array(c(symm(s501), symm(s502),
	symm(s503)), dim = c(50, 50, 3))))
print01Report(sienaGroupCreate(list(sdat, sdat)), modelname = "print01test4")
report <- readLines("print01test4.txt")
ties <- as.numeric(strsplit(trimws(sub("number of ties", "",
	grep("^number of ties", report, value = TRUE)[1])), " +")[[1]])
nEdges <- sum(symm(s501)) / 2
stopifnot(length(ties) == 6, all(ties[c(1, 4)] == nEdges))
unlink(c("print01test.txt", "print01test2.txt", "print01test3.txt",
	"print01test4.txt"))
setwd(owd)