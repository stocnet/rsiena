## transformScript
library(RSiena)
old <- c("mynet <- sienaDependent(array(c(s501, s502), dim=c(50, 50, 2)))",
	"x <- sienaDependent(a); y <- sienaDependent(b)",
	"mydata <- sienaDataCreate(mynet)",
	"myeff <- getEffects(mydata)",
	"myeff <- includeEffects(myeff, transTrip, cycle3)",
	"myalg <- sienaAlgorithmCreate(projname='x', seed=123, n3=500)",
	"ans <- siena07(myalg, data=mydata, effects=myeff, cl=mycl)")
owd <- setwd(tempdir())
transformScript(old, fileName = "new.R", logfile = "log.txt")
new <- readLines("new.R")
setwd(owd)
## a call of siena07 with cl stopped ("object 'mycl' not found")
stopifnot(any(grepl("siena(data=mydata, effects=myeff, cl=mycl",
	new, fixed = TRUE)))
## all occurrences on a line are replaced (only the first was)
stopifnot(any(new == "x <- as_dependent_rsiena(a); y <- as_dependent_rsiena(b)"),
	any(grepl("set_effect(myeff, list(transTrip, cycle3))", new, fixed = TRUE)),
	any(grepl("set_algorithm_saom(seed=123, n3=500)", new, fixed = TRUE)))