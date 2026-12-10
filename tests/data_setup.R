## Checks of the data setup: settings and composition change.
library(RSiena)
setwd(tempdir())

catchError <- function(expr)
{
	tryCatch({expr; ""}, error = function(e) conditionMessage(e))
}

mynet <- as_dependent_rsiena(array(c(s501, s502), dim = c(50, 50, 2)))
dat <- RSiena:::createSettings(make_data_rsiena(mynet), "mynet")
## make_specification() stopped in describeTheSetting() ("argument must be
## coercible to non-negative integer") for every data set with settings.
eff <- make_specification(dat)
stopifnot(sum(grepl("setting rate", eff$effectName)) == 2)
alg <- set_algorithm_saom(seed = 1, n3 = 10, nsub = 0)

## The C++ code printed each setting ("universal universal  up") when the
## data were set up. With one dependent variable and cond not given,
## estimation was conditional, which a settings model does not allow; it
## stopped after a long time with "Unlikely to terminate this epoch".
out <- capture.output(fit <- siena(dat, eff, control_algo = alg,
	batch = TRUE, silent = TRUE))
stopifnot(!any(grepl("universal", out)), !fit$cconditional)

## Asking for conditional estimation: a clear error (the check never ran).
msg <- catchError(siena(dat, eff,
	control_algo = set_algorithm_saom(seed = 1, n3 = 10, nsub = 0, cond = TRUE),
	batch = TRUE, silent = TRUE))
stopifnot(grepl("Conditional estimation is not possible for a settings", msg))

## Maximum likelihood: a clear error, not the C++ error "setting has not been
## terminated".
msg <- catchError(siena(dat, eff,
	control_algo = set_algorithm_saom(seed = 1, n3 = 10, nsub = 0,
		maxlike = TRUE),
	batch = TRUE, silent = TRUE))
stopifnot(grepl("Maximum likelihood estimation is not possible for a settings",
	msg))

## Settings in another order: an error that says which order is needed.
wrong <- dat
attr(wrong$depvars$mynet, "settingsinfo") <-
	rev(attr(wrong$depvars$mynet, "settingsinfo"))
msg <- catchError(siena(wrong, eff, control_algo = alg, batch = TRUE,
	silent = TRUE))
stopifnot(grepl("first setting must have type 'universal'", msg))

## Composition change: the joiners/leavers option of each node set (they
## were printed together, without the node sets).
stopifnot(identical(RSiena:::compositionChangeLines(c(Actors = "1")),
	"Joiners/leavers option: 1\n"))
stopifnot(identical(
	RSiena:::compositionChangeLines(c(Actors = "1", Firms = "3")),
	c("Joiners/leavers option for node set Actors: 1\n",
		"Joiners/leavers option for node set Firms: 3\n")))
