## Summarize the samples of profile.R: self and inclusive time per function,
## and self time per source line, using addr2line on the RSiena.dll of the
## profiling build (dev/profile/build.R).
## Usage: Rscript dev/profile/analyze.R <out.txt> <RSiena.dll> [top] [function]
## With a function name (a regular expression, e.g. "Network::tieValue"),
## also the callers of that function: the first frame above it that is
## another function, with the source line of the call.
tool <- function(name)
{
	p <- Sys.which(name)
	if (nzchar(p)) return(p)
	rtools <- Sys.getenv("RTOOLS45_HOME", "C:/rtools45")
	file.path(rtools, "x86_64-w64-mingw32.static.posix/bin", paste0(name, ".exe"))
}
args <- commandArgs(trailingOnly = TRUE)
samples <- args[1]; dll <- args[2]; ntop <- if (length(args) > 2) as.integer(args[3]) else 40
target <- if (length(args) > 3) args[4] else NULL
lines <- readLines(samples)
lines <- lines[nzchar(lines)]
st <- strsplit(trimws(lines), " ", fixed = TRUE)
cat("samples:", length(st), "\n")
all <- unique(unlist(st))
mod <- sub("!.*", "", all); off <- sub(".*!", "", all)
odp <- system2(tool("objdump"), c("-p", shQuote(dll)), stdout = TRUE)
base <- sub(".*ImageBase\\s+", "", grep("ImageBase", odp, value = TRUE)[1])
base <- as.numeric(paste0("0x", base))
isR <- mod == "RSiena.dll"
fn <- ifelse(isR, NA, paste0("[", mod, "]"))
if (any(isR))
{
	# return addresses point after the call: subtract 1 for non-leaf frames
	x <- base + as.numeric(paste0("0x", off[isR]))
	addr <- sprintf("0x%x%07x", as.integer(x %/% 2^28), as.integer(x %% 2^28))
	tf <- tempfile(); writeLines(addr, tf)
	res <- system2(tool("addr2line"), c("-f", "-C", "-e", shQuote(dll)), stdin = tf,
		stdout = TRUE)
	f <- res[seq(1, length(res), 2)]; loc <- res[seq(2, length(res), 2)]
	f <- sub("\\(.*", "", f)
	## with LTO, addr2line does not name some functions: then the nearest
	## preceding symbol of the symbol table
	unknown <- f == "??"
	if (any(unknown))
	{
		nm <- system2(tool("nm"), c("-n", "-C", shQuote(dll)), stdout = TRUE)
		nm <- grep("^[0-9a-f]{16} [tT] ", nm, value = TRUE)
		symAddr <- as.numeric(paste0("0x", substr(nm, 1, 16)))
		symName <- sub("\\(.*", "", substring(nm, 20))
		k <- findInterval(x[unknown], symAddr)
		f[unknown] <- ifelse(k > 0, symName[pmax(k, 1)], "??")
	}
	fn[isR] <- f
	locs <- setNames(sub(".*/src/", "", loc), all[isR])
}
names(fn) <- all
pr <- function(t, k) { t <- head(t, k); for (i in seq_along(t)) cat(sprintf("%6.1f%%  %s\n", 100 * t[[i]] / length(st), substr(names(t)[i], 1, 110))) }
leaf <- vapply(st, function(s) fn[[s[1]]], "")
self <- sort(table(leaf), decreasing = TRUE)
cat("\n== self (leaf function) ==\n")
pr(self, ntop)
incl <- table(unlist(lapply(st, function(s) unique(fn[s]))))
incl <- sort(incl, decreasing = TRUE)
cat("\n== inclusive ==\n")
pr(incl, ntop + 20)
## self by source line for the top RSiena leaves
leafAddr <- vapply(st, `[`, "", 1)
lr <- leafAddr[sub("!.*", "", leafAddr) == "RSiena.dll"]
ll <- sort(table(locs[lr]), decreasing = TRUE)
cat("\n== self by source line ==\n")
pr(ll, 40)
if (!is.null(target))
{
	callers <- character(0)
	for (s in st)
	{
		f <- fn[s]
		hit <- which(grepl(target, f))
		if (!length(hit) || hit[1] != 1) next
		k <- which(!grepl(target, f) & seq_along(f) > 1)
		if (!length(k)) next
		a <- s[k[1]]
		callers <- c(callers, paste0(f[k[1]], "  (",
			if (!is.null(locs[a]) && !is.na(locs[a])) locs[a] else "?", ")"))
	}
	cat("\n== callers of", target, "(self samples:", length(callers), ") ==\n")
	pr(sort(table(callers), decreasing = TRUE), 25)
	own <- vapply(st, function(s) grepl(target, fn[[s[1]]]), TRUE)
	cat("\n== self time of", target, "by source line ==\n")
	pr(sort(table(locs[leafAddr[own]]), decreasing = TRUE), 25)
}
