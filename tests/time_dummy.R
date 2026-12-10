## Time dummies for behavior effects: includeTimeDummy() and sienaTimeTest().
library(RSiena)
setwd(tempdir())

friends <- as_dependent_rsiena(array(c(s501, s502, s503), dim = c(50, 50, 3)))
drinking <- as_dependent_rsiena(s50a, type = "behavior")
dat <- make_data_rsiena(friends, drinking)
eff <- make_specification(dat)
eff <- set_effect(eff, avAlt, depvar = "drinking", covar1 = "friends",
	verbose = FALSE)
alg <- set_algorithm_saom(seed = 4, n3 = 100, nsub = 1)

## sienaTimeTest() tests the behavior effects too.
fit0 <- siena(dat, eff, control_algo = alg, batch = TRUE, silent = TRUE)
tt <- sienaTimeTest(fit0)
stopifnot("drinking average alter" %in% rownames(tt$EffectTest))

## A time dummy for a behavior effect gives the interaction with the effect
## of the dummy on the behavior; the dummy itself is fixed at 0, because
## linear has no time dummy.
invisible(capture.output(eff2 <- includeTimeDummy(eff, avAlt,
	depvar = "drinking", covar1 = "friends", timeDummy = "2")))
fit2 <- siena(dat, eff2, control_algo = alg, batch = TRUE, silent = TRUE)
names2 <- fit2$effects$effectName
interaction <- grepl("^drinking average alter x Dummy2", names2)
dummy <- grepl("^Dummy2:drinking: effect from", names2)
stopifnot(sum(interaction) == 1, sum(dummy) == 1)
stopifnot(fit2$effects$fix[dummy], !fit2$effects$fix[interaction])
stopifnot(is.finite(fit2$theta[interaction]))
