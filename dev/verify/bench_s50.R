## Speed of a default siena07() call on the s50 data (development tool).
## Default algorithm (sienaAlgorithmCreate(): nsub = 4, n3 = 1000), three
## models:
##   net:    s50 friendship, 3 waves, default effects (rates, outdegree,
##           reciprocity) + transitive triplets
##   netbeh: + drink behavior: egoX, altX, simX for drink, avAlt (influence)
##   ml:     net, maximum likelihood (maxlike = TRUE, otherwise default)
## Usage: Rscript dev/verify/bench_s50.R <lib> <out.rds> [reps] [nbrNodes] [models] [firstRep]
## (nbrNodes >= 2: useCluster = TRUE; threads in this branch, a PSOCK
## cluster in the original package; set R_LIBS to <lib> so that the PSOCK
## workers load the same build. models: comma-separated subset of
## net,netbeh,ml; default all three. Rep r uses seed 1000 + r; firstRep
## (default 1) lets single reps of two versions be run alternately.)
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/")
library(RSiena, lib.loc = lib)
out <- file.path(normalizePath(dirname(args[2]), winslash = "/"),
	basename(args[2]))
reps <- if (length(args) >= 3) as.integer(args[3]) else 3L
nodes <- if (length(args) >= 4) as.integer(args[4]) else 1L
models <- if (length(args) >= 5) strsplit(args[5], ",")[[1]] else
	c("net", "netbeh", "ml")
firstRep <- if (length(args) >= 6) as.integer(args[6]) else 1L
setwd(tempdir())

fr <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
drink <- sienaDependent(s50a, type = "behavior")
dNet <- sienaDataCreate(fr)
eNet <- includeEffects(getEffects(dNet), transTrip)
dBeh <- sienaDataCreate(fr, drink)
eBeh <- includeEffects(getEffects(dBeh), transTrip)
eBeh <- includeEffects(eBeh, egoX, altX, simX, interaction1 = "drink")
eBeh <- includeEffects(eBeh, avAlt, name = "drink", interaction1 = "fr")

res <- list()
one <- function(name, alg, data, eff, rep)
{
	t0 <- proc.time()[["elapsed"]]
	a <- siena07(alg, data = data, effects = eff, batch = TRUE, silent = TRUE,
		useCluster = nodes > 1, nbrNodes = nodes)
	el <- proc.time()[["elapsed"]] - t0
	cat(sprintf("%-7s rep %d: %7.2f s  tconv.max %.3f  theta %s\n", name, rep,
		el, a$tconv.max, paste(round(a$theta, 3), collapse = " ")))
	res[[length(res) + 1]] <<- list(model = name, rep = rep, elapsed = el,
		theta = a$theta, se = sqrt(diag(a$covtheta)), tconv.max = a$tconv.max)
}
for (r in firstRep - 1L + seq_len(reps))
{
	seed <- 1000 + r
	if ("net" %in% models)
		one("net", sienaAlgorithmCreate(seed = seed, projname = NULL), dNet,
			eNet, r)
	if ("netbeh" %in% models)
		one("netbeh", sienaAlgorithmCreate(seed = seed, projname = NULL), dBeh,
			eBeh, r)
	if ("ml" %in% models)
		one("ml", sienaAlgorithmCreate(maxlike = TRUE, seed = seed,
			projname = NULL), dNet, eNet, r)
}
saveRDS(res, out)
