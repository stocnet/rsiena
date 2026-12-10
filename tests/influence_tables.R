## Influence tables (interpret_influence / influenceTable).
library(RSiena)
net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
beh <- sienaDependent(s50a, type = "behavior")
d <- sienaDataCreate(net, beh)
e <- includeEffects(getEffects(d), avAlt, name = "beh", interaction1 = "net")
e <- includeEffects(e, avSim, name = "beh", interaction1 = "net")
used <- e[e$include, ]
## a fit object with the parts that influenceTable uses
fit <- list(theta = seq(0.1, by = 0.1, length.out = nrow(used)),
	requestedEffects = used, nwarm = 0,
	covtheta = diag(0.01, nrow(used)))
class(fit) <- "sienaFit"
th <- setNames(fit$theta, used$shortName)
zmean <- mean(colMeans(s50a))
smean <- attr(d$depvars$beh, "simMeans")[["net"]]
Delta <- attr(d$depvars$beh, "range")
cell <- function(ego, alt) {
	th[["linear"]] * (ego - zmean) + th[["quad"]] * (ego - zmean)^2 +
	th[["avAlt"]] * (ego - zmean) * (alt - zmean) +
	th[["avSim"]] * (1 - abs(alt - ego) / Delta - smean)
}
## levls.alt with another length than levls stopped with "number of items
## to replace is not a multiple of replacement length"; avSim was centered by
## the mean similarity over all pairs instead of over the ties of the network.
m <- influenceTable(fit, d, "net", "beh", levls = 1:5, levls.alt = c(2, 4),
	as.matrix = TRUE, silent = TRUE)
stopifnot(identical(dim(m), c(2L, 5L)),
	isTRUE(all.equal(unclass(m)[2, 3], cell(3, 4), check.attributes = FALSE)),
	isTRUE(all.equal(unclass(m)[1, 5], cell(5, 2), check.attributes = FALSE)))
## standard error: the weights have rows for alter and columns for ego
ww <- matrix(0, 2, 5)
ww[2, 4] <- 1
ww[2, 3] <- -1
out <- capture.output(suppressMessages(RSiena:::influenceTable.se(fit, d,
	"net", "beh", levls = 1:5, ww = ww, levls.alt = c(2, 4))))
stopifnot(any(grepl("^\\[1\\]", out)))
