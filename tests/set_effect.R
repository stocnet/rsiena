## set_effect with a list of effects must respect include = FALSE.
library(RSiena)

mynet <- as_dependent_rsiena(array(c(s501, s502, s503), dim = c(50, 50, 3)))
alcohol <- as_covariate_rsiena(s50a)
mydata <- make_data_rsiena(mynet, alcohol)
myeff <- make_specification(mydata)
myeff <- set_effect(myeff, list(egoX, altX, egoXaltX), covar1 = "alcohol",
                    verbose = FALSE)
included <- function(eff, sn) {
	eff$include[eff$shortName %in% sn & eff$type == "eval" &
		eff$interaction1 == "alcohol"]
}
stopifnot(all(included(myeff, c("egoX", "altX", "egoXaltX"))))

myeff2 <- set_effect(myeff, list(egoXaltX, altX), covar1 = "alcohol",
                     include = FALSE, verbose = FALSE)
stopifnot(!any(included(myeff2, c("egoXaltX", "altX"))))
stopifnot(all(included(myeff2, "egoX")))

## includeEffects and set_effect warn about a short name that matches no
## effect, also when the other names match (a misspelled name was ignored).
catchWarning <- function(expr)
{
	w <- NULL
	value <- withCallingHandlers(expr, warning = function(cond)
	{
		w <<- conditionMessage(cond)
		invokeRestart("muffleWarning")
	})
	list(value = value, warning = w)
}
r <- catchWarning(includeEffects(myeff, transTrip, trnsTrip, verbose = FALSE))
stopifnot(!is.null(r$warning), grepl("trnsTrip", r$warning))
stopifnot(r$value$include[r$value$shortName == "transTrip" &
	r$value$type == "eval"])
r <- catchWarning(set_effect(myeff, list(transTrip, cycle3x), verbose = FALSE))
stopifnot(!is.null(r$warning), grepl("cycle3x", r$warning))
r <- catchWarning(includeEffects(myeff, transTrip, cycle3, verbose = FALSE))
stopifnot(is.null(r$warning))

## The warning says what may have been meant.
r <- catchWarning(includeEffects(myeff, trnsTrip, verbose = FALSE))
stopifnot(grepl("did you mean transTrip", r$warning, fixed = TRUE),
	grepl("nothing was changed", r$warning, fixed = TRUE))
r <- catchWarning(includeEffects(myeff, transTrip, egoX, verbose = FALSE))
stopifnot(grepl("egoX (it exists with interaction1 = <alcohol>)", r$warning,
	fixed = TRUE))
r <- tryCatch(setEffect(myeff, egoX), error = conditionMessage)
stopifnot(grepl("it exists with interaction1 = <alcohol>", r, fixed = TRUE))

## Colors only when asked for or when the console shows them, and only when
## a short name was not found: blue for the changed effects, orange for the
## names not found.
## (the lines are messages)
printed <- function(expr)
{
	msgs <- character(0)
	withCallingHandlers(suppressWarnings(expr), message = function(m)
		{
			msgs <<- c(msgs, conditionMessage(m))
			invokeRestart("muffleMessage")
		})
	unlist(strsplit(sub("\n$", "", msgs), "\n"))
}
old <- options(RSiena.color = TRUE)
out <- printed(includeEffects(myeff, transTrip, trnsTrip))
stopifnot(any(grepl("\033[38;5;32m", out, fixed = TRUE)),
	any(grepl("\033[1;38;5;166m  trnsTrip: did you mean", out, fixed = TRUE)))
out <- printed(includeEffects(myeff, transTrip, cycle3))
stopifnot(!any(grepl("\033", out, fixed = TRUE)))
options(RSiena.color = FALSE)
out <- printed(includeEffects(myeff, transTrip, trnsTrip))
stopifnot(!any(grepl("\033", out, fixed = TRUE)),
	"Effects changed:" %in% out, "  trnsTrip: did you mean transTrip?" %in% out)
options(old)

## The parameter replaces "#" in the effect names (fixUpEffectNames, which
## now works on the columns instead of row by row).
gw <- setEffect(myeff, gwespFF, parameter = 30, verbose = FALSE)
stopifnot(any(grepl("GWESP I -> K -> J (30)", gw$effectName, fixed = TRUE)),
	!any(grepl("#", RSiena:::fixUpEffectNames(gw)$effectName, fixed = TRUE)),
	is.character(RSiena:::fixUpEffectNames(gw)$effectName))

## summary() of an effects object has no fileName (it was ignored); the print
## method of the summary writes the file.
f <- tempfile(fileext = ".txt")
invisible(utils::capture.output(print(summary(myeff), fileName = f)))
stopifnot(file.exists(f), any(grepl("outdegree", readLines(f))),
	!("fileName" %in% names(formals(RSiena:::summary.sienaEffects))))

## The tables of include*() and set*() are messages: suppressMessages()
## silences them and nothing goes to stdout (they were printed).
friends <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
alc <- coCovar(s50a[, 1])
drink <- sienaDependent(s50a, type = "behavior")
gdat <- sienaDataCreate(friends, alc, drink)
geff <- getEffects(gdat)
out <- utils::capture.output({
	e1 <- includeEffects(geff, transTrip)
	e2 <- setEffect(geff, transTrip, fix = TRUE)
	e3 <- includeInteraction(geff, recip, egoX, interaction1 = c("", "alc"))
	e4 <- includeTimeDummy(geff, transTrip, timeDummy = "2")
	e5 <- includeGMoMStatistics(geff, realrecip)
	e6 <- set_effect(geff, cycle3)
	e7 <- set_interaction(geff, list(recip, egoX), covar1 = c("", "alc"))
}, type = "output")
stopifnot(length(out) == 0)
msgs <- printed(includeTimeDummy(geff, transTrip, timeDummy = "2"))
stopifnot(any(grepl("transitive triplets", msgs)), length(msgs) < 10)
quiet <- character(0)
withCallingHandlers(suppressMessages({
	includeEffects(geff, transTrip)
	setEffect(geff, transTrip, fix = TRUE)
	includeInteraction(geff, recip, egoX, interaction1 = c("", "alc"))
	includeTimeDummy(geff, transTrip, timeDummy = "2")
}), message = function(m) quiet <<- c(quiet, conditionMessage(m)))
stopifnot(length(quiet) == 0)
