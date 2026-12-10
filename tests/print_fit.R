## print and xtable methods for sienaFit
library(RSiena)
d <- sienaDataCreate(friendship = sienaDependent(array(c(s501, s502),
	dim = c(50, 50, 2))))
e <- getEffects(d)
alg <- sienaAlgorithmCreate(projname = NULL, seed = 1, n3 = 50, nsub = 1,
	n2start = 10, silent = TRUE)
ans <- siena07(alg, data = d, effects = e, batch = TRUE, silent = TRUE)

## printing an expression with %>% stopped ("Cannot auto-generate filename")
`%>%` <- function(a, f) f(a)
out <- capture.output(print(ans %>% identity))
stopifnot(any(grepl("Estimates", out)))

## a variable ses elsewhere was used for the standard errors
ses <- 1:100
ans2 <- ans
ans2$covtheta <- NULL
tab <- RSiena:::sienaFitThetaTable(ans2)
stopifnot(all(tab$mydf$se[tab$mydf$row >= 1] == 0)) # (rates: vrate)

## LaTeX: \rule and \relax, not a carriage return
if (requireNamespace("xtable", quietly = TRUE))
{
	d2 <- sienaDataCreate(friendship = sienaDependent(array(c(s501, s502),
		dim = c(50, 50, 2))), drink = sienaDependent(s50a[, 1:2],
		type = "behavior"))
	ans3 <- siena07(alg, data = d2, effects = getEffects(d2), batch = TRUE,
		silent = TRUE)
	x <- xtable(ans3)
	stopifnot(!any(grepl("\r", x[["add.to.row"]]$command, fixed = TRUE)),
		any(grepl("\\rule", x[["add.to.row"]]$command, fixed = TRUE)))
}