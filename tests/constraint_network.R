## Network effects of Burt's constraint (parameter = version 1, 2, 3 as
## for the behavior effect constraint): constraint (s_i = c_i),
## constraint_alter (s_i = sum_j x_ij c_j), constraint_alter0
## (s_i = sum_j x_ij c_j without the tie i -> j; change statistic
## c_j without the tie), and the second and third terms of constraint
## (Everett and Borgatti 2020, eq. 3): constraintDens, constraintHier.
## Actors without contacts have 0.
## Change statistics and targets against a direct calculation.
library(RSiena)

## Burt's constraint, or with part "dens" / "hier" its terms
## (2/n^2) sum_j a_j and (1/n^2) sum_j a_j^2, a_j = sum_{q != j} p_qj
constraint_r <- function(x, i, version, part = "total") {
	s <- pmax(x, t(x))
	diag(s) <- 0
	ego <- if (version == 1) s else x
	alt <- if (version == 3) x else s
	contacts <- which(ego[i, ] == 1)
	n <- length(contacts)
	if (n == 0) {
		return(0)
	}
	pq <- alt / pmax(rowSums(alt), 1)
	total <- 0
	for (j in contacts) {
		a <- sum(pq[setdiff(contacts, j), j])
		total <- total + switch(part,
			total = (1 / n + a / n)^2,
			dens = 2 * a / n^2,
			hier = a^2 / n^2)
	}
	total
}
part_of <- c(constraint = "total", constraintDens = "dens",
	constraintHier = "hier")
toggled <- function(x, i, j, value) {
	x[i, j] <- value
	x
}
## the statistic of ego i
stat_i <- function(x, i, kind, version) {
	if (kind %in% names(part_of)) {
		return(constraint_r(x, i, version, part_of[[kind]]))
	}
	alters <- which(x[i, ] == 1)
	if (kind == "constraint_alter") {
		return(sum(vapply(alters, function(j) constraint_r(x, j, version),
			numeric(1))))
	}
	sum(vapply(alters, function(j) constraint_r(toggled(x, i, j, 0), j, version),
		numeric(1)))
}
## change statistic: with the tie minus without
change_ij <- function(x, i, j, kind, version) {
	if (kind == "constraint_alter0") {
		return(constraint_r(toggled(x, i, j, 0), j, version))
	}
	stat_i(toggled(x, i, j, 1), i, kind, version) -
		stat_i(toggled(x, i, j, 0), i, kind, version)
}

## the terms add up to the constraint, and reproduce Fig. 1 of Everett
## and Borgatti (2020): ego 1 with alters 2-6 (the printed labels of term 2
## and term 3 are interchanged between the two panels; the totals agree)
fig1 <- function(alter_ties) {
	x <- matrix(0, 6, 6)
	x[1, 2:6] <- 1
	x[alter_ties] <- 1
	pmax(x, t(x))
}
left <- fig1(rbind(c(2, 3), c(2, 4)))
right <- fig1(rbind(c(2, 3), c(4, 5)))
terms <- function(x) {
	c(1 / 5, constraint_r(x, 1, 1, "dens"), constraint_r(x, 1, 1, "hier"))
}
stopifnot(isTRUE(all.equal(terms(left), c(0.2, 2 / 15, 11 / 225))))
stopifnot(isTRUE(all.equal(terms(right), c(0.2, 0.16, 0.04))))
stopifnot(isTRUE(all.equal(sum(terms(left)), constraint_r(left, 1, 1))))
stopifnot(round(constraint_r(left, 1, 1), 3) == 0.382)
stopifnot(isTRUE(all.equal(constraint_r(right, 1, 1), 0.4)))

set.seed(5)
n <- 15
w1 <- matrix(rbinom(n * n, 1, 0.2), n)
diag(w1) <- 0
w1[3, ] <- 0
w1[, 3] <- 0  # an isolate
w2 <- w1
flip <- sample(which(row(w1) != col(w1)), 30)
w2[flip] <- 1 - w2[flip]
net <- as_dependent_rsiena(array(c(w1, w2), dim = c(n, n, 2)))
d <- make_data_rsiena(net)

for (kind in c("constraint", "constraint_alter", "constraint_alter0",
	"constraintDens", "constraintHier")) {
	for (version in 1:3) {
		eff <- make_specification(d)
		eff <- set_effect(eff, kind, character = TRUE, parameter = version)
		cc <- RSiena:::getChangeContributions(d, eff)
		k <- which(attr(cc, "effectNames") == kind)
		got <- do.call(rbind, cc[[1]][[1]][[k]])
		want <- matrix(0, n, n)
		for (i in 1:n) for (j in setdiff(1:n, i)) {
			want[i, j] <- change_ij(w1, i, j, kind, version) *
				(1 - 2 * w1[i, j])
		}
		stopifnot(isTRUE(all.equal(got, want, check.attributes = FALSE)))
		tg <- RSiena:::getTargets(d, eff)
		kt <- which(eff$shortName[eff$include] == kind)
		target <- sum(sapply(1:n, function(i) stat_i(w2, i, kind, version)))
		stopifnot(isTRUE(all.equal(tg[kt], target)))
		## endowment and creation: the sum of the change statistics over the
		## ties lost (network at the start; the target is minus that sum) or
		## gained (network at the end)
		lost <- which(w1 == 1 & w2 == 0, arr.ind = TRUE)
		gained <- which(w1 == 0 & w2 == 1, arr.ind = TRUE)
		expected <- c(
			endow = -sum(apply(lost, 1,
				function(r) change_ij(w1, r[1], r[2], kind, version))),
			creation = sum(apply(gained, 1,
				function(r) change_ij(w2, r[1], r[2], kind, version))))
		for (type in c("endow", "creation")) {
			effe <- make_specification(d)
			effe <- set_effect(effe, kind, character = TRUE, parameter = version,
				type = type)
			tg <- RSiena:::getTargets(d, effe)
			ke <- which(effe$shortName[effe$include] == kind &
				effe$type[effe$include] == type)
			stopifnot(isTRUE(all.equal(tg[ke], expected[[type]])))
		}
	}
}

## an estimation runs
eff <- make_specification(d)
eff <- set_effect(eff, constraint, parameter = 2)
eff <- set_effect(eff, constraint, parameter = 2, type = "endow")
ans <- siena(d, eff, control_algo = set_algorithm_saom(seed = 1, n3 = 50,
	nsub = 1), batch = TRUE, silent = TRUE)
stopifnot(all(is.finite(ans$theta)))
