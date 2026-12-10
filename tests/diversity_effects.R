## Diversity of a covariate V among the alters (out-ties) of an actor:
## D_i = number of distinct values (Div) or variance, dividing by the
## number of alters (Var); alters with missing V are left out.
## Network effects egoDivX, egoVarX (s_i = D_i), altDivX, altVarX
## (sum_j x_ij D_j), sameXVar (sum_j x_ij I{D_i = D_j}, distinct values),
## varXDiff, varXAbsDiff (sum_j x_ij (D_i - D_j), |D_i - D_j|; parameter 1
## distinct values, 2 variance); behavior effects divXAlt, varXAlt
## (z_i D_i). Change statistics and targets against a direct calculation,
## for a directed and a non-directed network.
library(RSiena)

div <- function(x, i, v, count) {
	vals <- v[x[i, ] == 1 & seq_along(v) != i]
	vals <- vals[!is.na(vals)]
	if (count) {
		return(length(unique(vals)))
	}
	if (length(vals) < 2) {
		return(0)
	}
	mean((vals - mean(vals))^2)
}
stat_i <- function(x, i, kind, v, count) {
	di <- div(x, i, v, count)
	alters <- setdiff(which(x[i, ] == 1), i)
	dj <- vapply(alters, function(j) div(x, j, v, count), numeric(1))
	switch(kind,
		ego = di,
		alt = sum(dj),
		same = sum(di == dj),
		diff = sum(di - dj),
		absdiff = sum(abs(di - dj)))
}
set_tie <- function(x, i, j, value, symmetric) {
	x[i, j] <- value
	if (symmetric) x[j, i] <- value
	x
}
check_network <- function(w1, w2, v, symmetric) {
	n <- nrow(w1)
	net <- as_dependent_rsiena(array(c(w1, w2), dim = c(n, n, 2)))
	d <- make_data_rsiena(net, v = as_covariate_rsiena(v))
	vc <- v  # centering does not change the diversity
	effs <- list(
		list("egoDivX", "ego", TRUE, 0), list("egoVarX", "ego", FALSE, 0),
		list("altDivX", "alt", TRUE, 0), list("altVarX", "alt", FALSE, 0),
		list("sameXVar", "same", TRUE, 0),
		list("varXDiff", "diff", FALSE, 2), list("varXDiff", "diff", TRUE, 1),
		list("varXAbsDiff", "absdiff", FALSE, 2),
		list("varXAbsDiff", "absdiff", TRUE, 1))
	for (e in effs) {
		eff <- make_specification(d)
		eff <- set_effect(eff, e[[1]], character = TRUE, covar1 = "v",
			parameter = e[[4]])
		cc <- RSiena:::getChangeContributions(d, eff)
		k <- which(attr(cc, "effectNames") == e[[1]])
		got <- do.call(rbind, cc[[1]][[1]][[k]])
		## delta[i, j]: s_i with the tie i -> j minus without, at the start
		delta <- matrix(0, n, n)
		for (i in 1:n) for (j in setdiff(1:n, i)) {
			delta[i, j] <- stat_i(set_tie(w1, i, j, 1, symmetric), i, e[[2]], vc,
				e[[3]]) - stat_i(set_tie(w1, i, j, 0, symmetric), i, e[[2]], vc,
				e[[3]])
		}
		want <- delta * (1 - 2 * w1)
		stopifnot(isTRUE(all.equal(got, want, check.attributes = FALSE)))
		tg <- RSiena:::getTargets(d, eff)
		kt <- which(eff$shortName[eff$include] == e[[1]])
		target <- sum(vapply(1:n, function(i) stat_i(w2, i, e[[2]], vc, e[[3]]),
			numeric(1)))
		stopifnot(isTRUE(all.equal(tg[kt], target)))
		## endowment and creation, as for the other network effects: the sum
		## of the change statistics over the ties lost (in the network at the
		## start of the period; the target is minus that sum) or gained (in
		## the network at the end of the period)
		delta2 <- matrix(0, n, n)
		for (i in 1:n) for (j in setdiff(1:n, i)) {
			delta2[i, j] <- stat_i(set_tie(w2, i, j, 1, symmetric), i, e[[2]], vc,
				e[[3]]) - stat_i(set_tie(w2, i, j, 0, symmetric), i, e[[2]], vc,
				e[[3]])
		}
		for (type in c("endow", "creation")) {
			effe <- make_specification(d)
			effe <- set_effect(effe, e[[1]], character = TRUE, covar1 = "v",
				parameter = e[[4]], type = type)
			tg <- RSiena:::getTargets(d, effe)
			ke <- which(effe$shortName[effe$include] == e[[1]] &
				effe$type[effe$include] == type)
			expected <- if (type == "endow") {
				-sum(delta[w1 == 1 & w2 == 0])
			} else {
				sum(delta2[w1 == 0 & w2 == 1])
			}
			stopifnot(isTRUE(all.equal(tg[ke], expected)))
		}
	}
}

set.seed(7)
n <- 15
v <- sample(1:3, n, replace = TRUE)
v[4] <- NA
w1 <- matrix(rbinom(n * n, 1, 0.25), n)
diag(w1) <- 0
w2 <- w1
flip <- sample(which(row(w1) != col(w1)), 30)
w2[flip] <- 1 - w2[flip]
check_network(w1, w2, v, symmetric = FALSE)
## non-directed: a tie i - j also changes D_j
s1 <- pmax(w1, t(w1))
s2 <- pmax(w2, t(w2))
check_network(s1, s2, v, symmetric = TRUE)

## behavior effects: change statistics D_i (network at the start of the
## period); target z_i(end) D_i(network at the start)
z <- s50a[1:n, 1:2]
net <- as_dependent_rsiena(array(c(w1, w2), dim = c(n, n, 2)))
d <- make_data_rsiena(net, beh = as_dependent_rsiena(z, type = "behavior"),
	v = as_covariate_rsiena(v))
for (e in list(list("divXAlt", TRUE), list("varXAlt", FALSE))) {
	eff <- make_specification(d)
	eff <- set_effect(eff, e[[1]], character = TRUE, depvar = "beh",
		covar1 = "v", covar2 = "net")
	cc <- RSiena:::getChangeContributions(d, eff)
	k <- which(attr(cc, "effectNames") == e[[1]])
	ch <- sapply(cc[[1]][[1]][[k]], function(x) if (is.na(x[3])) -x[1] else x[3])
	di <- vapply(1:n, function(i) div(w1, i, v, e[[2]]), numeric(1))
	stopifnot(isTRUE(all.equal(ch, di)))
	tg <- RSiena:::getTargets(d, eff)
	kt <- which(eff$shortName[eff$include] == e[[1]])
	stopifnot(isTRUE(all.equal(tg[kt], sum((z[, 2] - mean(z)) * di))))
}
## an estimation runs
eff <- make_specification(d)
eff <- set_effect(eff, egoDivX, covar1 = "v")
eff <- set_effect(eff, egoDivX, covar1 = "v", type = "endow")
eff <- set_effect(eff, divXAlt, depvar = "beh", covar1 = "v", covar2 = "net")
ans <- siena(d, eff, control_algo = set_algorithm_saom(seed = 1, n3 = 50,
	nsub = 1), batch = TRUE, silent = TRUE)
stopifnot(all(is.finite(ans$theta)))
