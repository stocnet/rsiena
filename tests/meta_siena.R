## siena08() with a list of fits; the summary's count of score tests.
library(RSiena)

## a fit with only what siena08 uses
fakeFit <- function(theta, se, score = NA)
{
	fit <- list(theta = theta, covtheta = diag(se^2), tconv = c(0.01, -0.02),
		version = "1", x = list(projname = "proj"),
		requestedEffects = data.frame(type = "eval",
			effectName = c("outdegree (density)", "reciprocity")),
		test = c(FALSE, !is.na(score)), testresulto = score)
	class(fit) <- "sienaFit"
	fit
}
fits <- list(fakeFit(c(-2, 1.5), c(0.2, 0.3), 1.2),
	fakeFit(c(-2.3, 1.2), c(0.25, 0.3), -0.4),
	fakeFit(c(-1.8, 1.9), c(0.2, 0.35), 0.8))
meta <- siena08(fits)
## All fits have the same projname, so the names are added; these were
## "(TRUE1)" and "(NA)" (the deparsed local variable fitList).
stopifnot(identical(unique(as.character(meta$thetadf$projname)),
	c("proj(fits1)", "proj(fits2)", "proj(fits3)")))

## summary: the number of valid score tests per project is 1 (this counted
## the missing ones).
out <- capture.output(print(summary(meta)))
stopifnot(all(grepl("found was 1\\.", grep("valid score tests", out,
	value = TRUE))))