## Samples outside .Call in an Rprof file: by the multi_siena-level caller
## and by source line (needs line.profiling = TRUE).
args <- commandArgs(trailingOnly = TRUE)
L <- readLines(args[1])
files <- sub("^#File [0-9]+: ", "", grep("^#File", L, value = TRUE))
L <- L[!grepl("^(#|sample.interval)", L)]
L <- L[nzchar(L)]
n <- length(L)
noCall <- L[!grepl('".Call"', L, fixed = TRUE)]
cat("samples", n, " outside .Call", length(noCall),
	sprintf("(%.1f%%)\n", 100 * length(noCall) / n))
frames <- lapply(strsplit(noCall, " "), function(x) gsub('"', "", x[!grepl("^[0-9]+#", x)]))
key <- c("sampleVaryingParameters", "sampleConstantParameters", "sampleShift",
	"bayesLoglik", "currentLoglik", "keepLoglik", "dmvnorm2", "initializeBayes",
	"improveMH", "bayesChainSteps", "cycleIteration", "MCMCcycle")
who <- vapply(frames, function(f) { k <- f[f %in% key]; if (length(k)) k[1] else f[length(f)] }, "")
tb <- sort(table(who), decreasing = TRUE)
print(round(100 * tb / n, 2))
## innermost line reference per sample
ln <- vapply(strsplit(noCall, " "), function(x) { r <- grep("^[0-9]+#[0-9]+$", x, value = TRUE); if (length(r)) r[1] else NA_character_ }, "")
ln <- ln[!is.na(ln)]
fi <- as.integer(sub("#.*", "", ln)); li <- sub(".*#", "", ln)
lab <- paste0(basename(files[fi]), ":", li)
tl <- sort(table(lab), decreasing = TRUE)
cat("\nby line (% of all samples):\n")
print(round(100 * head(tl, 25) / n, 2))
