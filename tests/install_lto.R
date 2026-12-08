## install_lto: the Makevars settings and the reading of R's Makeconf.
## (The installation itself takes minutes and is not run here.)
library(RSiena)

mv <- RSiena:::ltoMakevars(4, windows = TRUE)
stopifnot(
	"LTO = -flto=4" %in% mv,
	"NM = $(BINPREF)gcc-nm" %in% mv,
	"SHLIB_CXXLDFLAGS += $(CXXFLAGS)" %in% mv,
	!any(grepl("^CXXFLAGS", mv)))

mv <- RSiena:::ltoMakevars(4, windows = FALSE, clang = TRUE)
stopifnot(
	"LTO = -flto" %in% mv,
	"CXXFLAGS += $(LTO)" %in% mv,
	!any(grepl("gcc-nm", mv)))

## the flags of profile-guided optimization go with the LTO flag
mv <- RSiena:::ltoMakevars(2, windows = TRUE,
	extra = c("-fprofile-use=C:/p", "-fprofile-partial-training"))
stopifnot("LTO = -flto=2 -fprofile-use=C:/p -fprofile-partial-training" %in% mv)

## copying a source folder leaves out the folders that are not needed
s <- file.path(tempfile(), "rsiena")
dir.create(file.path(s, "src"), recursive = TRUE)
dir.create(file.path(s, ".git"))
writeLines("x", file.path(s, "src", "a.cpp"))
w <- tempfile()
dir.create(w)
b <- RSiena:::ltoCopySource(s, w)
stopifnot(file.exists(file.path(b, "src", "a.cpp")),
	!dir.exists(file.path(b, ".git")))
unlink(c(dirname(s), w), recursive = TRUE)

## where the source of the installed version is found
u <- RSiena:::ltoSourceUrls(list(Package = "RSiena", Version = "1.6.15",
	Repository = "CRAN"), repos = c(CRAN = "https://cran.example.org/"))
stopifnot(identical(u, c(
	"https://cran.example.org/src/contrib/RSiena_1.6.15.tar.gz",
	"https://cloud.r-project.org/src/contrib/RSiena_1.6.15.tar.gz",
	"https://cran.example.org/src/contrib/Archive/RSiena/RSiena_1.6.15.tar.gz",
	"https://cloud.r-project.org/src/contrib/Archive/RSiena/RSiena_1.6.15.tar.gz")))
u <- RSiena:::ltoSourceUrls(list(Package = "RSiena", Version = "1.7.1",
	RemoteType = "github", RemoteUsername = "stocnet", RemoteRepo = "rsiena",
	RemoteSha = "abc123", Repository = "CRAN"))
stopifnot(identical(u,
	"https://github.com/stocnet/rsiena/archive/abc123.tar.gz"))
u <- RSiena:::ltoSourceUrls(list(Package = "RSiena", Version = "1.7.1",
	Repository = "https://stocnet.r-universe.dev"))
stopifnot(identical(u[1],
	"https://stocnet.r-universe.dev/src/contrib/RSiena_1.7.1.tar.gz"))
## installed from a local folder: no source known
stopifnot(length(RSiena:::ltoSourceUrls(list(Package = "RSiena",
	Version = "1.7.1"))) == 0)

## the version of a source folder and tarball
d <- file.path(tempfile(), "RSiena")
dir.create(d, recursive = TRUE)
writeLines(c("Package: RSiena", "Version: 1.6.0"), file.path(d, "DESCRIPTION"))
stopifnot(identical(unname(RSiena:::ltoSourceDescription(d)),
	c("RSiena", "1.6.0")))
tb <- tempfile(fileext = ".tar.gz")
old <- setwd(dirname(d))
utils::tar(tb, "RSiena", compression = "gzip", tar = "internal")
setwd(old)
stopifnot(identical(unname(RSiena:::ltoSourceDescription(tb)),
	c("RSiena", "1.6.0")))

## no downgrade without force
v <- package_version
stopifnot(RSiena:::ltoCheckVersion(v("1.7.1"), v("1.7.1")))
stopifnot(RSiena:::ltoCheckVersion(v("1.7.2"), v("1.7.1")))
stopifnot(RSiena:::ltoCheckVersion(v("1.6.0"), v("1.7.1"), force = TRUE))
stopifnot(inherits(try(RSiena:::ltoCheckVersion(v("1.6.0"), v("1.7.1")),
	silent = TRUE), "try-error"))
## install_lto stops before it compiles anything
stopifnot(inherits(try(install_lto(d), silent = TRUE), "try-error"))
unlink(c(dirname(d), tb), recursive = TRUE)
