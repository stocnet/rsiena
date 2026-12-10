## The C++ maximum of a continuous behavior variable started at the smallest
## positive double (numeric_limits<double>::min()) instead of the lowest
## one, so for a variable with only negative values the maximum was about 0
## and the range too large. The range enters the similarity of network
## effects with the variable as covariate (simX). Shifting the variable
## must leave the similarity, and so the simX statistic, unchanged.
library(RSiena)
setwd(tempdir())

set.seed(123)
y1 <- rnorm(50, 0, 3)
y2 <- exp(-0.1) * y1 + ((exp(-0.1) - 1) * 1 / -0.1) +
  rnorm(50, 0, sqrt((exp(-0.2) - 1) / (-0.2 * 1^2)))

sim_x_target <- function(shift) {
  friend <- as_dependent_rsiena(array(c(s501, s502), dim = c(50, 50, 2)))
  behavior <- as_dependent_rsiena(matrix(c(y1, y2) + shift, 50, 2),
    type = "continuous"
  )
  mydata <- make_data_rsiena(friend, behavior)
  myeff <- make_specification(mydata, onePeriodSde = TRUE)
  myeff <- includeEffects(myeff, simX, interaction1 = "behavior",
    name = "friend"
  )
  alg <- set_algorithm_saom(seed = 321, n3 = 5, nsub = 0, simOnly = TRUE)
  ans <- siena(
    data = mydata, effects = myeff, batch = TRUE, silent = TRUE,
    control_algo = alg
  )
  ans$targets[ans$effects$shortName == "simX"]
}

negative <- sim_x_target(-100)
positive <- sim_x_target(100)
stopifnot(length(negative) == 1, abs(negative - positive) < 1e-8)
