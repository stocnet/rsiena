## Final benchmark of the multi_siena changes: speed, effective sample size
## (bulk ESS) and convergence (rank-normalized split R-hat), for
##   original     multiSiena 1.2.40 with RSiena 1.6.14, unchanged
##                (dev/verify/lib_multi_baseline + lib_baseline): only the
##                usual algorithm, serially (it has no adaptive direction
##                sampling, and nbrNodes >= 2 stops with an error, bug 9);
##   new_serial   this branch, the usual algorithm, serially (the like-for-
##                like comparison with the original);
##   checkpoint   this branch before Step 27 (robert-checkpoint-ads,
##                dev/verify/lib_checkpoint), with nbrNodes threads;
##   new          this branch now (dev/verify/lib_dev), with nbrNodes threads;
## the methods
##   std  K = 4 independent runs of the usual algorithm,
##   ads  one run with adaptive direction sampling, K = 4 chains;
## each library with its own defaults (nImproveMH, nrunMHBatches, mult, ...);
## only nprewarm, nwarm, nmain and the model are set (as in ads_rhat.R, which
## is the worker: a frozen copy of it is run, so ads_rhat.R may be edited
## meanwhile). The runs are scheduled so that the threads in use do not
## exceed the number of cores, the longest first, all configurations mixed,
## so they have about the same load on the machine.
##
## Usage: Rscript dev/verify/final_benchmark.R <rstan lib> [model S|M|B]
##          [nmain] [nbrNodes] [seeds, e.g. 0,10,20] [cores] [out.rds]
##   defaults: S, 150, 4, 0,10,20, 24, dev/verify/final_benchmark.rds
## Reports per configuration and method (means over the seeds): elapsed time,
## max R-hat, number of parameters with R-hat > 1.01, min and median ESS,
## ESS per minute; ratios against the original and the checkpoint; and
## whether the posterior means agree with the original within Monte Carlo
## error.
args <- commandArgs(trailingOnly = TRUE)
toolsLib <- normalizePath(args[1], winslash = "/")
model <- if (length(args) >= 2) args[2] else "S"
nMainArg <- if (length(args) >= 3) as.integer(args[3]) else 150L
nodes <- if (length(args) >= 4) as.integer(args[4]) else 4L
seeds <- if (length(args) >= 5) as.integer(strsplit(args[5], ",")[[1]]) else
	c(0L, 10L, 20L)
cores <- if (length(args) >= 6) as.integer(args[6]) else 24L
out <- if (length(args) >= 7) args[7] else "dev/verify/final_benchmark.rds"

configs <- list(
	original = list(lib = "dev/verify/lib_multi_baseline;dev/verify/lib_baseline",
		methods = "std", nodes = 1L),
	new_serial = list(lib = "dev/verify/lib_dev", methods = "std", nodes = 1L),
	checkpoint = list(lib = "dev/verify/lib_checkpoint",
		methods = "std,random", nodes = nodes),
	new = list(lib = "dev/verify/lib_dev", methods = "std,random",
		nodes = nodes))
for (cf in configs)
{
	stopifnot(all(dir.exists(strsplit(cf$lib, ";")[[1]])))
}
rscript <- file.path(R.home("bin"), "Rscript")
work <- file.path(tempdir(), "final_benchmark")
dir.create(work, showWarnings = FALSE)
worker <- file.path(work, "ads_rhat.R")
stopifnot(file.copy("dev/verify/ads_rhat.R", worker, overwrite = TRUE))

## the runs: the serial ones (longest) first, then mixed by seed
grid <- expand.grid(config = names(configs), seed = seeds,
	stringsAsFactors = FALSE)
grid$threads <- sapply(configs[grid$config], `[[`, "nodes")
grid <- grid[order(grid$threads, grid$seed), ]
rownames(grid) <- NULL
grid$rds <- file.path(work, sprintf("%s_%d.rds", grid$config, grid$seed))
grid$log <- file.path(work, sprintf("%s_%d.log", grid$config, grid$seed))
unlink(c(grid$rds, grid$log, paste0(grid$log, ".err")))
cat(sprintf("final benchmark: model %s, nmain %d, nbrNodes %d, seeds %s, %d cores\n",
	model, nMainArg, nodes, paste(seeds, collapse = ","), cores))
print(grid[, c("config", "seed", "threads")], row.names = FALSE)

## library defaults; the methods are set per run (inherited at the launch)
Sys.setenv(ADS_NIMPROVE = "default", ADS_BATCHES = "default",
	ADS_MULT = "default")
launch <- function(r)
{
	cf <- configs[[grid$config[r]]]
	Sys.setenv(ADS_METHODS = cf$methods)
	system2(rscript, c(shQuote(worker), shQuote(cf$lib), shQuote(toolsLib),
		model, "4", nMainArg, cf$nodes, shQuote(grid$rds[r]), grid$seed[r]),
		stdout = grid$log[r], stderr = paste0(grid$log[r], ".err"),
		wait = FALSE)
}
## system2(wait = FALSE) gives no handle: a run is finished when its .rds
## exists (written at the end of ads_rhat.R) or its log shows an error
finished <- function(r)
{
	err <- suppressWarnings(tryCatch(readLines(paste0(grid$log[r], ".err")),
		error = function(e) character(0)))
	file.exists(grid$rds[r]) || any(grepl("^Error|Execution halted", err))
}
t0 <- proc.time()[["elapsed"]]
waiting <- seq_len(nrow(grid))
active <- integer(0)
while (length(waiting) > 0 || length(active) > 0)
{
	active <- active[!vapply(active, finished, logical(1))]
	repeat
	{
		free <- cores - sum(grid$threads[active])
		fits <- waiting[grid$threads[waiting] <= free]
		if (length(fits) == 0) break
		r <- fits[1]
		launch(r)
		cat(sprintf("%6.1f min  start %s seed %d\n",
			(proc.time()[["elapsed"]] - t0) / 60, grid$config[r], grid$seed[r]))
		active <- c(active, r)
		waiting <- setdiff(waiting, r)
	}
	Sys.sleep(5)
}
Sys.sleep(2) # let the last saveRDS finish
cat(sprintf("all runs finished after %.1f min\n",
	(proc.time()[["elapsed"]] - t0) / 60))

res <- lapply(seq_len(nrow(grid)), function(r)
	if (file.exists(grid$rds[r])) readRDS(grid$rds[r]) else NULL)
failed <- vapply(res, is.null, logical(1))
if (any(failed))
{
	cat("FAILED runs (see the logs in", work, "):\n")
	print(grid[failed, c("config", "seed")])
}

## summary per configuration and method
methods <- c(std = "std", ads = "random")
rows <- list()
for (cn in names(configs))
{
	for (m in names(methods))
	{
		rr <- res[grid$config == cn & !failed]
		rr <- Filter(function(x) !is.null(x[[methods[[m]]]]), rr)
		if (length(rr) == 0) next
		s <- lapply(rr, `[[`, methods[[m]])
		rows[[paste(cn, m)]] <- data.frame(config = cn, method = m,
			threads = configs[[cn]]$nodes, runs = length(s),
			elapsed_min = mean(sapply(s, `[[`, "elapsed")) / 60,
			max_rhat = mean(sapply(s, function(x) max(x$rhat))),
			n_rhat_gt_1.01 = mean(sapply(s, function(x) sum(x$rhat > 1.01))),
			min_ess = mean(sapply(s, function(x) min(x$ess))),
			median_ess = mean(sapply(s, function(x) median(x$ess))),
			min_ess_per_min = mean(sapply(s, function(x)
				60 * min(x$ess) / x$elapsed)),
			median_ess_per_min = mean(sapply(s, function(x)
				60 * median(x$ess) / x$elapsed)))
	}
}
tab <- do.call(rbind, rows)
rownames(tab) <- NULL
cat("\nmeans over the seeds (", nMainArg,
	" main iterations per chain; std = 4 runs together):\n", sep = "")
print(format(tab, digits = 3), row.names = FALSE)

get1 <- function(cn, m, col)
{
	v <- tab[tab$config == cn & tab$method == m, col]
	if (length(v) == 1) v else NA
}
compare <- function(label, cn, m, refCn, refM)
{
	cat(sprintf("  %-34s time x%.2f faster  min ESS/min x%.2f  median ESS/min x%.2f  max R-hat %.3f -> %.3f\n",
		label,
		get1(refCn, refM, "elapsed_min") / get1(cn, m, "elapsed_min"),
		get1(cn, m, "min_ess_per_min") / get1(refCn, refM, "min_ess_per_min"),
		get1(cn, m, "median_ess_per_min") /
			get1(refCn, refM, "median_ess_per_min"),
		get1(refCn, refM, "max_rhat"), get1(cn, m, "max_rhat")))
}
cat("\ngains:\n")
compare("new_serial std vs original std", "new_serial", "std", "original", "std")
compare(sprintf("new std (%d thr) vs original std", nodes), "new", "std",
	"original", "std")
compare(sprintf("new ads (%d thr) vs original std", nodes), "new", "ads",
	"original", "std")
compare("new std vs checkpoint std", "new", "std", "checkpoint", "std")
compare("new ads vs checkpoint ads", "new", "ads", "checkpoint", "ads")
compare("new ads vs new std", "new", "ads", "new", "std")

## posterior means against the original, pooled over seeds and methods,
## difference in units of its Monte Carlo standard error
pooled <- function(cn)
{
	s <- unlist(lapply(res[grid$config == cn & !failed], function(x)
		x[intersect(c("std", "random"), names(x))]), recursive = FALSE)
	if (length(s) == 0) return(NULL)
	w <- sapply(s, `[[`, "ess")
	list(mean = rowSums(sapply(s, `[[`, "mean") * w) / rowSums(w),
		sd = rowMeans(sapply(s, `[[`, "sd")), ess = rowSums(w))
}
ref <- pooled("original")
zs <- list()
cat("\nposterior means (mu, eta, variances in Sigma), pooled over seeds and methods:\n")
pm <- list(original = ref$mean)
for (cn in setdiff(names(configs), "original"))
{
	p <- pooled(cn)
	if (is.null(p) || is.null(ref)) next
	pm[[cn]] <- p$mean
	zs[[cn]] <- (p$mean - ref$mean) / sqrt(ref$sd^2 / ref$ess + p$sd^2 / p$ess)
}
print(round(do.call(rbind, pm), 3))
cat("difference from the original / Monte Carlo se:\n")
print(round(do.call(rbind, zs), 2))
for (cn in names(zs))
{
	cat(sprintf("  %-11s max |diff| / MC se %.2f (%s), max |diff| / posterior sd %.3f\n",
		cn, max(abs(zs[[cn]])),
		if (max(abs(zs[[cn]])) < 3.5) "within Monte Carlo error" else
			"LARGER than Monte Carlo error",
		max(abs(pm[[cn]] - ref$mean) / ref$sd)))
}

saveRDS(list(grid = grid, results = res, table = tab, z = zs,
	settings = list(model = model, nmain = nMainArg, nbrNodes = nodes,
	seeds = seeds, cores = cores)), out)
cat("saved", out, "\n")
