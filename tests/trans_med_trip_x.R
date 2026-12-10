## transMedTripX: transitive mediated triplets weighted by the covariate of
## the mediator h (h -> i, h -> j, i -> j):
## s_i = sum_{j,h} x_ij x_hi x_hj v_h, change statistic for i -> j
## sum_h x_hi x_hj v_h. Target and change statistics against a direct
## count, for a covariate and for a behavior variable.
library(RSiena)
set.seed(3)
n <- 20
w1 <- matrix(rbinom(n * n, 1, 0.2), n)
diag(w1) <- 0
w2 <- w1
flip <- sample(which(row(w1) != col(w1)), 40)
w2[flip] <- 1 - w2[flip]
v <- rnorm(n)
z1 <- sample(1:4, n, replace = TRUE)
z2 <- pmin(4, pmax(1, z1 + sample(-1:1, n, replace = TRUE)))

## the change statistics of all egos (rows) and alters (columns) at
## network x, with mediator weights vc; sign as RSiena: negative for an
## existing tie
direct_change <- function(x, vc) {
	ch <- (t(x) %*% (x * vc))   # [i, j] = sum_h x_hi x_hj vc_h
	diag(ch) <- 0
	ch * (1 - 2 * x)
}
direct_stat <- function(x, vc) {
	sum(x * (t(x) %*% (x * vc)))
}
change_matrix <- function(cc, period, k) {
	do.call(rbind, cc[[1]][[period]][[k]])
}

net <- as_dependent_rsiena(array(c(w1, w2), dim = c(n, n, 2)))

## covariate
d <- make_data_rsiena(net, v = as_covariate_rsiena(v))
eff <- make_specification(d)
eff <- set_effect(eff, transMedTripX, covar1 = "v")
k <- which(eff$shortName[eff$include] == "transMedTripX") - 1  # no rate
vc <- v - mean(v)
cc <- RSiena:::getChangeContributions(d, eff)
stopifnot(isTRUE(all.equal(change_matrix(cc, 1, k), direct_change(w1, vc),
	check.attributes = FALSE)))
tg <- RSiena:::getTargets(d, eff)
stopifnot(isTRUE(all.equal(tg[eff$shortName[eff$include] == "transMedTripX"],
	direct_stat(w2, vc))))

## behavior variable: the value at the start of the period (centered by
## the mean over all waves); also in the target, which has the network at
## the end of the period (as for all network effects of a behavior)
beh <- as_dependent_rsiena(cbind(z1, z2), type = "behavior")
d2 <- make_data_rsiena(net, beh)
eff2 <- make_specification(d2)
eff2 <- set_effect(eff2, transMedTripX, covar1 = "beh")
sel <- eff2$include & eff2$name == "net"
k2 <- which(eff2$shortName[sel] == "transMedTripX") - 1
zbar <- mean(c(z1, z2))
cc2 <- RSiena:::getChangeContributions(d2, eff2)
stopifnot(isTRUE(all.equal(change_matrix(cc2, 1, k2),
	direct_change(w1, z1 - zbar), check.attributes = FALSE)))
tg2 <- RSiena:::getTargets(d2, eff2)
stopifnot(isTRUE(all.equal(tg2[eff2$shortName[eff2$include] ==
	"transMedTripX"], direct_stat(w2, z1 - zbar))))

## an estimation runs (batched contributions in the simulation)
ans <- siena(d, eff, control_algo = set_algorithm_saom(seed = 1, n3 = 50,
	nsub = 1), batch = TRUE, silent = TRUE)
stopifnot(all(is.finite(ans$theta)))
