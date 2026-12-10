## The observed network that sienaGOF extracts must keep the ties (i, i) of
## a bipartite network: sparseMatrixExtraction0 set its diagonal to 0.
library(RSiena)
set.seed(1)
n <- 10
m <- 6
w1 <- matrix(rbinom(n * m, 1, 0.3), n, m)
w2 <- w1
w2[1, 1] <- 1
w2[2, 2] <- 1
senders <- sienaNodeSet(n, "senders")
receivers <- sienaNodeSet(m, "receivers")
bip <- sienaDependent(array(c(w1, w2), dim = c(n, m, 2)), type = "bipartite",
	nodeSet = c("senders", "receivers"))
dat <- sienaDataCreate(bip, nodeSets = list(senders, receivers))
obsData <- list(Data1 = dat)
for (extract in list(RSiena:::sparseMatrixExtraction0,
	RSiena:::sparseMatrixExtraction))
{
	x <- extract(NULL, obsData, NULL, period = 1, groupName = "Data1",
		varName = "bip")
	stopifnot(x[1, 1] == 1, x[2, 2] == 1, sum(x) == sum(w2))
}
