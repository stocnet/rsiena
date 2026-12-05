## Compares result files of multi_stat_check.R: the mean over seeds of the
## posterior means (and sds), with the standard error from the spread
## between seeds, and z = difference / standard error of the difference.
## Usage: Rscript dev/verify/multi_stat_compare.R <ref.rds> <new.rds> [<new2.rds> ...]
args <- commandArgs(trailingOnly = TRUE)
summ <- function(f)
{
	r <- readRDS(f)
	m <- sapply(r, `[[`, "mean")
	s <- sapply(r, `[[`, "sd")
	list(mean = rowMeans(m), se = apply(m, 1, sd) / sqrt(ncol(m)),
		sd = rowMeans(s), acc = mean(sapply(r, `[[`, "accept")),
		secs = mean(sapply(r, `[[`, "secs")))
}
ref <- summ(args[1])
for (f in args[-1])
{
	new <- summ(f)
	z <- (new$mean - ref$mean) / sqrt(ref$se^2 + new$se^2)
	cat("\n", basename(args[1]), "vs", basename(f), "\n")
	print(round(cbind(ref = ref$mean, new = new$mean, se.ref = ref$se,
		se.new = new$se, z = z, sd.ref = ref$sd, sd.new = new$sd), 3))
	cat(sprintf("acceptance %.3f vs %.3f; mean seconds %.1f vs %.1f; max |z| %.2f\n",
		ref$acc, new$acc, ref$secs, new$secs, max(abs(z))))
}
