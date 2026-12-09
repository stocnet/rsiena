## Build for profiling: the same build as install_lto() (link-time and
## profile-guided optimization, AVX2 paths), with debug information (-g) and
## without stripping (DLLFLAGS without -s), into a separate library. Also
## compiles the sampler (sampler.dll). Windows with Rtools.
##
## Usage, from the repository folder, with an RSiena that has install_lto
## (1.7.1 or later) installed in lib.loc of the first argument or the
## default library:
##   Rscript dev/profile/build.R <profile-lib> [pgo: TRUE|FALSE]
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1], winslash = "/", mustWork = FALSE)
pgo <- if (length(args) >= 2) as.logical(args[2]) else TRUE
dir.create(lib, showWarnings = FALSE, recursive = TRUE)
here <- normalizePath("dev/profile", winslash = "/")

## sampler.dll
gxx <- Sys.which("g++")
if (!nzchar(gxx))
{
	rtools <- Sys.getenv("RTOOLS45_HOME", "C:/rtools45")
	gxx <- file.path(rtools, "x86_64-w64-mingw32.static.posix/bin/g++.exe")
}
status <- system2(gxx, c("-O2", "-shared", "-static-libgcc", "-static-libstdc++",
	"-o", shQuote(file.path(here, "sampler.dll")),
	shQuote(file.path(here, "sampler.cpp")), "-lwinmm", "-lpsapi"))
if (status != 0) stop("could not compile sampler.cpp")

## the profiling build of RSiena
rsiena <- if (requireNamespace("RSiena", lib.loc = lib, quietly = TRUE))
	lib else NULL
ns <- loadNamespace("RSiena", lib.loc = rsiena)
ns$ltoInstall(source = normalizePath("."), lib = lib, pgo = pgo,
	force = TRUE, extraFlags = "-g",
	extraMakevars = "DLLFLAGS = -static-libgcc")
cat("Profiling build in", lib, "\n")
