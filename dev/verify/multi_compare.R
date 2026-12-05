## Compares two result files of multi_baseline.R.
## Usage: Rscript dev/verify/multi_compare.R <reference.rds> <new.rds>
## Lines of printed output and tables that contain dates or the package
## version, and "version" attributes, are left out of the comparison. Results that are an error in the
## reference are reported, not compared.
args <- commandArgs(trailingOnly = TRUE)
a <- readRDS(args[1])
b <- readRDS(args[2])
volatile <- function(x)
{
	attr(x, "version") <- NULL
	if (is.character(x)) x[!grepl("[0-9]{4}|[Vv]ersion|Date|date", x)] else x
}
ok <- TRUE
for (n in union(names(a), names(b)))
{
	x <- a[[n]]; y <- b[[n]]
	if (is.character(x) && length(x) == 1 && startsWith(x, "error:"))
	{
		cat(sprintf("%-12s reference: %s\n%-12s new: %s\n", n, x, "",
			if (is.character(y)) y else "results"))
		next
	}
	same <- identical(volatile(x), volatile(y))
	if (!same)
	{
		ok <- FALSE
		cmp <- all.equal(volatile(x), volatile(y))
		cat(sprintf("%-12s DIFFERENT: %s\n", n,
			paste(head(cmp, 3), collapse = "; ")))
		if (is.list(x) && is.list(y))
			for (m in union(names(x), names(y)))
				if (!identical(x[[m]], y[[m]]))
				{
					d <- tryCatch(max(abs(unlist(x[[m]]) - unlist(y[[m]])),
						na.rm = TRUE), error = function(e) NA, warning =
						function(w) NA)
					cat(sprintf("    %-22s max abs difference %s\n", m,
						format(d, digits = 3)))
				}
	}
	else cat(sprintf("%-12s IDENTICAL\n", n))
}
cat("\nMULTI:", if (ok) "IDENTICAL" else "DIFFERENT", "\n")
