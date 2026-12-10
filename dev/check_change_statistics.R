## Brute-force check of the change statistics of all one-mode network
## evaluation effects (MAINTAINERS 14.8): for 10 egos and all alters, the
## change contribution of toggling the tie i -> j (getChangeContributions,
## at s501) is compared with the change of ego i's own statistic
## (getTheActorStatistics at the end of the period, for s501 and for s501
## with the tie toggled). Prints the effects that differ, with an example.
## Takes about a minute. Run with Rscript from the package root.
library(RSiena)
x <- s501
cov <- coCovar(s50s[, 1], centered = FALSE)
cov2 <- coCovar(s50s[, 3], centered = FALSE)
w <- coDyadCovar(s503)
make_data <- function(x2) {
  sienaDataCreate(net = sienaDependent(array(c(s501, x2), dim = c(50, 50, 2)), allowOnly = FALSE),
    cov = cov, cov2 = cov2, w = w)
}
dat0 <- make_data(s502)
eff <- getEffects(dat0)
rows <- which(eff$type == "eval" & eff$name == "net" &
  !grepl("unspInt|^rate|Rate", eff$shortName))
eff$include[rows] <- TRUE
eff$include[eff$type == "rate"] <- FALSE
eff$include[eff$shortName == "Rate"] <- TRUE
ok <- try(RSiena:::getTheActorStatistics(make_data(x), eff))
if (inherits(ok, "try-error")) stop("actor statistics fail")
cc <- RSiena:::getChangeContributions(dat0, eff)
cnames <- attr(cc, "effectNames"); ctypes <- attr(cc, "effectTypes")
a0 <- RSiena:::getTheActorStatistics(make_data(x), eff)
anames <- attr(a0, "effectNames"); atypes <- attr(a0, "effectTypes")
stats0 <- a0[[1]][[2]]
stopifnot(identical(cnames, anames), identical(ctypes, atypes)); ev <- which(atypes == "eval")
egos <- seq(1, 50, by = 5)
maxerr <- setNames(numeric(length(ev)), anames[ev]); nerr <- maxerr
example <- setNames(character(length(ev)), anames[ev])
for (i in egos) for (j in setdiff(1:50, i)) {
  x1 <- x; x1[i, j] <- 1 - x1[i, j]
  st <- RSiena:::getTheActorStatistics(make_data(x1), eff)[[1]][[2]]
  for (m in seq_along(ev)) {
    k <- ev[m]
    kc <- k
    found <- cc[[1]][[1]][[kc]][[i]][j]
    expected <- st[[k]][i] - stats0[[k]][i]
    e <- abs(found - expected)
    if (is.na(e)) e <- Inf
    if (e > 1e-8) {
      nerr[m] <- nerr[m] + 1
      if (e > maxerr[m]) {
        maxerr[m] <- e
        example[m] <- sprintf("%d->%d x=%d found %g expected %g", i, j, x[i, j], found, expected)
      }
    }
  }
}
bad <- which(nerr > 0)
cat("effects checked:", length(ev), " with differences:", length(bad), "\n")
for (m in bad) cat(sprintf("%-22s n=%3d max=%8.4g  %s\n", names(nerr)[m], nerr[m], maxerr[m], example[m]))