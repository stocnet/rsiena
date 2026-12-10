## selectionTable() and selectionTableWithMax(): egoDiffX and egoPlusAltX.
library(RSiena)

alc <- s50a[, 1]
xd <- sienaDataCreate(net = sienaDependent(array(c(s501, s502),
	dim = c(50, 50, 2))), alc = coCovar(alc))
vmean <- attr(xd$cCovars$alc, "mean")
## a fit object with only what the selection tables use
fakeFit <- function(shortNames, theta)
{
	list(theta = theta, requestedEffects = data.frame(name = "net",
		interaction1 = "alc", type = "eval", include = TRUE,
		shortName = shortNames, stringsAsFactors = FALSE))
}
levls <- 1:5

## egoDiffX: the effect is (alter - ego) * centered ego (C++
## CovariateDiffEgoEffect); the uncentered ego was used.
st <- selectionTable(fakeFit("egoDiffX", 1), xd, "net", "alc",
	levls = levls, silent = TRUE)
stopifnot(isTRUE(all.equal(st$select,
	(st$vego - vmean) * (st$valter - st$vego))))

## egoPlusAltX in selectionTableWithMax: the maxima over alters were
## computed with 2 * (alter - ego). The function is linear in alter, so the
## maximum per ego is that of the table rows.
x2 <- fakeFit(c("egoPlusAltX", "egoDiffX"), c(0.5, 0.3))
sm <- RSiena:::selectionTableWithMax(x2, xd, "net", "alc", levls = levls,
	silent = TRUE)
tab <- sm[sm$kind == 1, ]
maxRows <- sm[sm$kind == 2, ]
stopifnot(isTRUE(all.equal(as.vector(maxRows$select),
	as.vector(tapply(tab$select, tab$vego, max)))))