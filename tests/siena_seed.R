## Checks for siena() and functions around it.
library(RSiena)
setwd(tempdir())

catchError <- function(expr)
{
	tryCatch({expr; ""}, error = function(e) conditionMessage(e))
}

mynet <- as_dependent_rsiena(array(c(s501, s502, s503), dim = c(50, 50, 3)))
mydata <- make_data_rsiena(mynet)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, transTrip, verbose = FALSE)
quick <- set_algorithm_saom(n3 = 50, nsub = 1)

## siena() without a seed stores the seed it drew, so the run can be repeated
## (it used to write the seed nowhere).
ans1 <- siena(mydata, myeff, control_algo = quick, batch = TRUE, silent = TRUE)
stopifnot(is.numeric(ans1$seed), length(ans1$seed) == 1)
ans2 <- siena(mydata, myeff,
	control_algo = set_algorithm_saom(n3 = 50, nsub = 1, seed = ans1$seed),
	batch = TRUE, silent = TRUE)
stopifnot(ans2$seed == ans1$seed, isTRUE(all.equal(ans1$theta, ans2$theta)))

## siena08() with fits that all have the same estimate says so (it stopped
## with "'xmin' not less than 'xmax'").
msg <- catchError(siena08(ans1, b1 = ans1, projname = NULL))
stopifnot(grepl("All fits have the same estimate", msg))

## An included template "unspInt" row, without the effects that interact,
## gives a clear error (it gave "R_ExternalPtrAddr: argument of type NILSXP").
eff_unsp <- suppressWarnings(includeEffects(myeff, unspInt, verbose = FALSE))
msg <- catchError(siena(mydata, eff_unsp, control_algo = quick, batch = TRUE,
	silent = TRUE))
stopifnot(grepl("without the effects that interact", msg),
	grepl("includeInteraction", msg))

## includeInteraction() names the short name it did not find.
msg <- catchError(includeInteraction(myeff, recip, noSuchEffect,
	verbose = FALSE))
stopifnot(grepl("Second effect not found", msg), grepl("noSuchEffect", msg))

## Notes that were written with cat() are messages, so that
## suppressMessages() silences them.
out <- capture.output(alg <- suppressMessages(
	sienaAlgorithmCreate(projname = "seedtest")))
stopifnot(length(out) == 0)
msgs <- character(0)
withCallingHandlers(sienaAlgorithmCreate(projname = "seedtest"),
	message = function(m)
	{
		msgs <<- c(msgs, conditionMessage(m))
		invokeRestart("muffleMessage")
	})
stopifnot(any(grepl("output file", msgs)))

## set.seed() before siena07() without a seed in the algorithm makes the
## run reproducible: siena07() removed the user's .Random.seed, so that R
## started from the time and process id (siena() already kept it).
alg07 <- sienaAlgorithmCreate(n3 = 50, nsub = 1, projname = NULL)
set.seed(1)
s1 <- siena07(alg07, data = mydata, effects = myeff, batch = TRUE,
	silent = TRUE)
after1 <- runif(1)
set.seed(1)
s2 <- siena07(alg07, data = mydata, effects = myeff, batch = TRUE,
	silent = TRUE)
after2 <- runif(1)
stopifnot(identical(s1$theta, s2$theta), identical(after1, after2))

## siena() with n3 = 1 (as simulate() of a sienaBayesFit with nsim = 1);
## it stopped with "missing value where TRUE/FALSE needed".
sim_one <- siena(mydata, myeff, control_algo = set_algorithm_saom(
	simOnly = TRUE, nsub = 0, n3 = 1, seed = 1), batch = TRUE, silent = TRUE)
stopifnot(nrow(sim_one$sf) == 1)
