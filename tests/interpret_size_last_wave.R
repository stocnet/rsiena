## interpret_size(getChangeStats = TRUE) gives the change statistics and
## toggle probabilities also for the last observation; the other components
## are for the starts of the periods only.
library(RSiena)

mynet <- as_dependent_rsiena(array(c(s501, s502, s503), dim = c(50, 50, 3)))
mybeh <- as_dependent_rsiena(s50a, type = "behavior")
mydata <- make_data_rsiena(mynet, mybeh)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, list(recip, transTrip), verbose = FALSE)
myeff <- set_effect(myeff, inPop, verbose = FALSE)
myeff <- set_effect(myeff, quad, depvar = "mybeh", include = FALSE,
	verbose = FALSE)
myeff <- set_effect(myeff, indeg, depvar = "mybeh", covar1 = "mynet",
	verbose = FALSE)
theta <- c(-2, 2, 0.3, -0.1, 0.2, 0.1)

ri <- interpret_size(myeff, mydata, theta = theta, getChangeStats = TRUE)
for (v in c("mynet", "mybeh"))
{
	x <- ri[[v]]
	# 3 observations: 2 periods, 3 waves of change statistics
	stopifnot(length(x$expectedRI) == 2, ncol(x$sigmas) == 2,
		length(x$changeStatistics) == 3, dim(x$toggleProbabilities)[3] == 3)
}

## The change statistics at the last observation are those of the data with
## the last observation as the first one (effects without centered or
## changing covariates, so that the reversed data give the same values).
revdata <- local({
	mynet <- as_dependent_rsiena(array(c(s503, s502), dim = c(50, 50, 2)))
	mybeh <- as_dependent_rsiena(s50a[, 3:2], type = "behavior")
	make_data_rsiena(mynet, mybeh)
})
reveff <- make_specification(revdata)
reveff <- set_effect(reveff, list(recip, transTrip), verbose = FALSE)
reveff <- set_effect(reveff, inPop, verbose = FALSE)
reveff <- set_effect(reveff, quad, depvar = "mybeh", include = FALSE,
	verbose = FALSE)
reveff <- set_effect(reveff, indeg, depvar = "mybeh", covar1 = "mynet",
	verbose = FALSE)
ri2 <- interpret_size(reveff, revdata, theta = theta, getChangeStats = TRUE)
for (v in c("mynet", "mybeh"))
{
	stopifnot(isTRUE(all.equal(ri[[v]]$changeStatistics[[3]],
		ri2[[v]]$changeStatistics[[1]])))
	stopifnot(isTRUE(all.equal(ri[[v]]$toggleProbabilities[, , 3],
		ri2[[v]]$toggleProbabilities[, , 1])))
}
# the last observation differs from the start of the last period
stopifnot(!isTRUE(all.equal(ri$mynet$changeStatistics[[3]],
	ri$mynet$changeStatistics[[2]])))

## Without getChangeStats nothing changes; getChangeContributions gives the
## last observation only if asked.
ri0 <- interpret_size(myeff, mydata, theta = theta)
stopifnot(isTRUE(all.equal(ri0$mynet$sigmas, ri$mynet$sigmas)),
	is.null(ri0$mynet$changeStatistics))
cc <- RSiena:::getChangeContributions(mydata, myeff)
cc3 <- RSiena:::getChangeContributions(mydata, myeff, lastObservation = TRUE)
stopifnot(length(cc[[1]]) == 2, length(cc3[[1]]) == 3,
	identical(cc[[1]][[2]], cc3[[1]][[2]]))
