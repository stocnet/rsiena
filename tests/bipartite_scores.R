## Scores of two-mode networks read the network cache past its end for the
## no-change option (alter m), in NetworkVariable::accumulateScores. The
## values read had no effect on the scores, but the session could crash:
## about 4 in 10 sessions of this script did, in the 9th or 10th repetition.
## The test therefore repeats the simulation; it also checks that the
## simulated statistics are finite and the same for every repetition.
library(RSiena)

set.seed(1)
wb <- array(rbinom(30 * 12 * 3, 1, 0.2), dim = c(30, 12, 3))
for (k in 2:3) {
  wb[, , k] <- abs(wb[, , k - 1] - matrix(rbinom(30 * 12, 1, 0.15), 30, 12))
}
bip <- sienaDependent(wb, type = "bipartite", nodeSet = c("A", "E"))
db <- sienaDataCreate(
  net = bip,
  nodeSets = list(sienaNodeSet(30, "A"), sienaNodeSet(12, "E"))
)
algb <- sienaAlgorithmCreate(
  simOnly = TRUE, nsub = 0, n3 = 10, seed = 3,
  projname = NULL
)
effb <- getEffects(db)

first <- NULL
for (rep in 1:40) {
  sb <- siena07(algb,
    data = db, effects = effb, batch = TRUE, silent = TRUE,
    returnDeps = TRUE
  )
  stopifnot(all(is.finite(sb$sf)))
  if (is.null(first)) {
    first <- sb$sf
  } else {
    stopifnot(identical(sb$sf, first))
  }
}
