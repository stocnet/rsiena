## RSiena:::actorTargets() (actor statistics of a behavior variable, for
## multiple imputation) stopped when the data also contained a network.
library(RSiena)
beh <- sienaDependent(s50a, type = "behavior")
net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
d <- sienaDataCreate(beh)
dn <- sienaDataCreate(net, beh)
a <- RSiena:::actorTargets(d, getEffects(d), "beh", 1)
en <- includeEffects(getEffects(dn), avAlt, name = "beh", interaction1 = "net")
an <- RSiena:::actorTargets(dn, en, "beh", 1)
stopifnot(identical(dim(an$targets), c(50L, 3L)),
	isTRUE(all.equal(an$targets[, 1:2], a$targets)))

## Closing the report file when none is open was an error (in on.exit of
## siena07 it hid the error that came before it).
RSiena:::Report(openfiles = TRUE, type = "n")
RSiena:::Report(closefiles = TRUE)
RSiena:::Report(closefiles = TRUE)
