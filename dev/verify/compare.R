## Compares two result files produced by run_examples.R.
## Usage: Rscript dev/verify/compare.R dev/verify/baseline.rds dev/verify/dev.rds

suppressMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
a <- readRDS(args[1])$runs
b <- readRDS(args[2])$runs

maxdiff <- function(x, y) {
	if (is.null(x) && is.null(y)) return(0)
	if (isS4(x) || isS4(y)) {
		x <- tryCatch(as.matrix(x), error = function(e) x)
		y <- tryCatch(as.matrix(y), error = function(e) y)
		if (isS4(x) || isS4(y)) return(if (identical(x, y)) 0 else Inf)
	}
	if (is.list(x) || is.list(y)) {
		if (!identical(length(x), length(y))) return(Inf)
		if (length(x) == 0) return(0)
		return(max(mapply(maxdiff, x, y), 0))
	}
	if (is.character(x) || is.logical(x)) return(if (identical(x, y)) 0 else Inf)
	x <- as.numeric(x); y <- as.numeric(y)
	if (length(x) != length(y)) return(Inf)
	if (length(x) == 0) return(0)
	bothna <- is.na(x) & is.na(y)
	if (any(xor(is.na(x), is.na(y)))) return(Inf)
	d <- abs(x[!bothna] - y[!bothna])
	if (length(d) == 0) 0 else max(d)
}

## Status per run:
##   IDENTICAL  every field within 1e-10
##   CLOSE      the estimates (theta, se, rate) agree within `tol` (default
##              0.005, i.e. the same to 2 decimals); other fields may differ
##   DIFFERS    otherwise
## Optional 3rd argument: tol.
tol <- if (length(args) >= 3) as.numeric(args[3]) else 0.005
keyFields <- c("theta", "se", "rate")

allok <- TRUE
for (nm in union(names(a), names(b))) {
	if (is.null(a[[nm]]) || is.null(b[[nm]])) {
		cat(sprintf("%-18s missing in one file\n", nm)); allok <- FALSE; next
	}
	flds <- setdiff(union(names(a[[nm]]), names(b[[nm]])), "elapsed")
	d <- sapply(flds, function(f) maxdiff(a[[nm]][[f]], b[[nm]][[f]]))
	bad <- d[d > 1e-10]
	keyd <- d[intersect(keyFields, names(d))]
	status <- if (length(bad) == 0) "IDENTICAL" else
		if (all(keyd <= tol)) "CLOSE" else "DIFFERS"
	if (status == "DIFFERS") allok <- FALSE
	cat(sprintf("%-19s %-9s time %7.2fs -> %7.2fs", nm, status,
		a[[nm]]$elapsed, b[[nm]]$elapsed))
	if (length(bad)) cat("  [", paste(sprintf("%s=%.2g",
		names(keyd), keyd), collapse = ", "), "]")
	cat("\n")
}
cat(if (allok) sprintf("\nALL RUNS MATCH (tolerance %g on %s)\n", tol,
	paste(keyFields, collapse = "/")) else "\nSOME RUNS DIFFER\n")
