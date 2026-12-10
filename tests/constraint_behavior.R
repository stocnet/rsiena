## Behavior effect of ego's constraint (constraint, parameter = version):
## s_i = z_i (c_i - cbar), c_i Burt's constraint of i, cbar the mean
## constraint of all actors in the observed networks; actors without
## contacts have constraint 0. Versions: 1 all ties symmetrized,
## 2 ego's out-ties with symmetrized alter ties, 3 fully directed.
## Change statistics and targets against a direct calculation.
library(RSiena)

constraint_r <- function(x, i, version) {
	s <- pmax(x, t(x))
	diag(s) <- 0
	ego <- if (version == 1) s else x
	alt <- if (version == 3) x else s
	contacts <- which(ego[i, ] == 1)
	n <- length(contacts)
	if (n == 0) {
		return(NA)
	}
	pq <- alt / pmax(rowSums(alt), 1)  # p_qj for the alters q
	total <- 0
	for (j in contacts) {
		others <- setdiff(contacts, j)
		total <- total + (1 / n + sum(pq[others, j] / n))^2
	}
	total
}
constraints_r <- function(x, version) {
	sapply(seq_len(nrow(x)), function(i) constraint_r(x, i, version))
}

w1 <- s501
w2 <- s502
w1[5, ] <- 0  # an actor without out-ties at wave 1
z <- s50a[, 1:2]
net <- as_dependent_rsiena(array(c(w1, w2), dim = c(50, 50, 2)))
beh <- as_dependent_rsiena(z, type = "behavior")
d <- make_data_rsiena(net, beh)
zc <- z - mean(z)

for (version in 1:3) {
	eff <- make_specification(d)
	eff <- set_effect(eff, constraint, depvar = "beh", covar1 = "net",
		parameter = version)
	c1 <- constraints_r(w1, version)
	c2 <- constraints_r(w2, version)
	c1[is.na(c1)] <- 0
	c2[is.na(c2)] <- 0
	cbar <- mean(c(c1, c2))
	cc1 <- c1 - cbar
	cc <- RSiena:::getChangeContributions(d, eff)
	k <- which(attr(cc, "effectNames") == "constraint")
	## change +1 (NA at the maximum: then minus the change -1)
	ch <- sapply(cc[[1]][[1]][[k]], function(v) if (is.na(v[3])) -v[1] else v[3])
	stopifnot(isTRUE(all.equal(ch, cc1)))
	tg <- RSiena:::getTargets(d, eff)
	kt <- which(eff$shortName[eff$include] == "constraint")
	## target: behavior at the end, network at the start of the period (as
	## for all behavior effects of a network); cbar from both waves
	stopifnot(isTRUE(all.equal(tg[kt], sum(zc[, 2] * cc1))))
}
## version 1 is Burt's constraint of the symmetrized network: for actor 1
## of a star with a tie between two leaves, by hand
x <- matrix(0, 4, 4)
x[1, 2:4] <- 1
x[2, 3] <- 1
## contacts 2, 3, 4 (p = 1/3); p_23 = 1/2, p_32 = 1/2:
## (1/3 + 1/6)^2 + (1/3 + 1/6)^2 + (1/3)^2
stopifnot(isTRUE(all.equal(constraint_r(x, 1, 1), 1/4 + 1/4 + 1/9)))

## an estimation runs
eff <- make_specification(d)
eff <- set_effect(eff, constraint, depvar = "beh", covar1 = "net",
	parameter = 3)
ans <- siena(d, eff, control_algo = set_algorithm_saom(seed = 1, n3 = 50,
	nsub = 1), batch = TRUE, silent = TRUE)
stopifnot(all(is.finite(ans$theta)))
