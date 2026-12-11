# Categorical covariate effects with negative or centered covariate values.
# sameXInPop (parameter 3) uses every integer value as a category;
# homXOutAct2 and sameXVInPop use only the values >= 1. A negative value
# stopped the estimation ("minimum of covariate is negative"), also for
# homXOutAct2 with a centered covariate (the coCovar default), where the
# categories now are the original values.
library(RSiena)

net <- sienaDependent(array(c(s501, s502), dim = c(50, 50, 2)))
alc <- s50a[, 1] # values 1 to 5

total_statistics <- function(cov_values, centered, short_name, parameter,
                             cov2_values = NULL) {
  x <- coCovar(cov_values, centered = centered)
  if (is.null(cov2_values)) {
    dat <- sienaDataCreate(net, x)
    eff <- getEffects(dat)
    eff <- setEffect(eff, short_name, interaction1 = "x",
                     parameter = parameter, include = TRUE,
                     character = TRUE)
  } else {
    y <- coCovar(cov2_values, centered = FALSE)
    dat <- sienaDataCreate(net, x, y)
    eff <- getEffects(dat)
    eff <- setEffect(eff, short_name, interaction1 = "x",
                     interaction2 = "y", parameter = parameter, include = TRUE,
                     character = TRUE)
  }
  stats <- RSiena:::getTheActorStatistics(dat, eff)
  k <- which(eff$include & eff$type == "eval")
  k <- match(short_name, eff$shortName[k])
  sum(stats[[1]][[2]][[k]])
}

# sameXInPop, parameter 3: the categories do not depend on the coding
for (p in 3:4) {
  s_pos <- total_statistics(alc, FALSE, "sameXInPop", p)
  s_neg <- total_statistics(alc - 4, FALSE, "sameXInPop", p)
  stopifnot(isTRUE(all.equal(s_pos, s_neg)), s_pos > 0)
}

# homXOutAct2: values below 1 are not categories
low <- alc - 2 # -1 to 3
for (p in 1:3) {
  s_neg <- total_statistics(low, FALSE, "homXOutAct2", p)
  s_zero <- total_statistics(pmax(low, 0), FALSE, "homXOutAct2", p)
  stopifnot(isTRUE(all.equal(s_neg, s_zero)), s_neg > 0)
  # a centered covariate: the categories are the original values
  s_cent <- total_statistics(alc, TRUE, "homXOutAct2", p)
  s_raw <- total_statistics(alc, FALSE, "homXOutAct2", p)
  stopifnot(isTRUE(all.equal(s_cent, s_raw)), s_raw > 0)
}

# sameXVInPop: offered for negative low integers, values below 1 not counted
smoke <- s50s[, 1] # values 1 to 3
for (p in c(1, 3)) {
  s_neg <- total_statistics(low, FALSE, "sameXVInPop", p, smoke)
  s_zero <- total_statistics(pmax(low, 0), FALSE, "sameXVInPop", p, smoke)
  stopifnot(isTRUE(all.equal(s_neg, s_zero)), s_neg > 0)
}
