#/******************************************************************************
# * SIENA: Simulation Investigation for Empirical Network Analysis
# *
# * Web: https://www.stats.ox.ac.uk/~snijders/siena/
# *
# * File: install_lto.r
# *
# * Description: Reinstall RSiena from source with link-time optimization.
# *****************************************************************************/

##@install_lto Utilities Reinstall RSiena from source with link-time optimization
install_lto <- function(source = NULL, lib = NULL, jobs = NULL,
	repos = getOption("repos"), force = FALSE, quiet = FALSE)
{
	## the RSiena that is loaded now
	installedDesc <- utils::packageDescription(pkgname,
		lib.loc = dirname(pkgpath))
	installed <- package_version(installedDesc$Version)
	if (is.null(source))
	{
		## the source of the installed version: its GitHub commit or the
		## repository (CRAN, current or archive) that it came from
		urls <- ltoSourceUrls(installedDesc, repos)
		if (!length(urls))
		{
			stop("RSiena ", installed, " was not installed from CRAN or ",
				"GitHub, so its source is not known.\nGive the folder or ",
				"tarball of the source: install_lto(\"path/to/rsiena\").",
				call. = FALSE)
		}
		source <- ltoDownload(urls, quiet = quiet)
		if (is.null(source))
		{
			stop("the source of RSiena ", installed, " could not be ",
				"downloaded from\n  ", paste(urls, collapse = "\n  "),
				"\nGive the folder or tarball of the source: ",
				"install_lto(\"path/to/rsiena\").", call. = FALSE)
		}
		on.exit(unlink(source), add = TRUE)
	}
	source <- normalizePath(source, winslash = "/", mustWork = TRUE)
	srcDesc <- ltoSourceDescription(source)
	if (!identical(unname(srcDesc[["Package"]]), pkgname))
	{
		stop(source, " is not the source of ", pkgname, call. = FALSE)
	}
	ltoCheckVersion(package_version(srcDesc[["Version"]]), installed, force)

	if (is.null(lib))
	{
		lib <- dirname(pkgpath)
	}
	lib <- normalizePath(lib, winslash = "/", mustWork = TRUE)
	if (is.null(jobs))
	{
		jobs <- parallel::detectCores()
		jobs <- if (is.na(jobs)) 2L else max(1L, jobs - 1L)
	}
	jobs <- as.integer(jobs)
	if (length(jobs) != 1 || is.na(jobs) || jobs < 1)
	{
		stop("jobs must be a positive whole number")
	}
	windows <- .Platform$OS.type == "windows"

	## If R was built with LTO, R CMD INSTALL --use-LTO does it;
	## otherwise the same settings go into a temporary Makevars file.
	installOpts <- "--preclean"
	if (nzchar(ltoOptFromMakeconf()))
	{
		installOpts <- c(installOpts, "--use-LTO")
		makevars <- NULL
	}
	else
	{
		clang <- !windows && grepl("clang", rCmdConfig("CXX"))
		makevars <- tempfile("Makevars_lto_")
		old <- tools::makevars_user()
		writeLines(c(if (length(old)) readLines(old[1]),
				ltoMakevars(jobs, windows = windows, clang = clang)), makevars)
		on.exit(unlink(makevars), add = TRUE)
	}
	oldEnv <- Sys.getenv(c("R_MAKEVARS_USER", "MAKEFLAGS"), unset = NA)
	on.exit(
		for (v in names(oldEnv))
		{
			if (is.na(oldEnv[[v]])) Sys.unsetenv(v)
			else do.call(Sys.setenv, as.list(oldEnv[v]))
		}, add = TRUE)
	if (!is.null(makevars))
	{
		Sys.setenv(R_MAKEVARS_USER = makevars)
	}
	Sys.setenv(MAKEFLAGS = paste0("-j", jobs))

	## On Windows the DLL of a loaded package cannot be replaced.
	sameLib <- normalizePath(dirname(pkgpath), winslash = "/",
		mustWork = FALSE) == lib
	if (windows && sameLib && pkgname %in% names(getLoadedDLLs()))
	{
		library.dynam.unload(pkgname, pkgpath)
	}
	built <- function()
	{
		tryCatch(utils::packageDescription(pkgname, lib.loc = lib,
				fields = "Built"), error = function(e) NA, warning =
			function(w) NA)
	}
	before <- built()
	if (!quiet)
	{
		message("Installing RSiena ", srcDesc[["Version"]], " from ", source,
			" into ", lib, " with link-time optimization (", jobs,
			" jobs).\nThis takes a few minutes.")
	}
	utils::install.packages(source, lib = lib, repos = NULL,
		type = "source", INSTALL_opts = installOpts, quiet = quiet)
	after <- built()
	if (is.na(after) || identical(before, after))
	{
		stop("the installation failed; see the messages above.",
			if (windows) " Rtools must be installed.")
	}
	if (!quiet)
	{
		message("Done. Restart R before you use RSiena again.")
	}
	invisible(lib)
}

##@ltoSourceUrls Utilities where the source of an installed RSiena can be found
## desc: its packageDescription. GitHub (remotes, pak, devtools) by commit;
## otherwise the repository it came from (Repository field), current version
## and archive. Nothing for an installation from a local folder or tarball.
ltoSourceUrls <- function(desc, repos = getOption("repos"))
{
	version <- desc$Version
	file <- paste0(desc$Package, "_", version, ".tar.gz")
	if (identical(tolower(desc$RemoteType), "github") &&
		!is.null(desc$RemoteSha) && !is.null(desc$RemoteUsername) &&
		!is.null(desc$RemoteRepo))
	{
		return(paste0("https://github.com/", desc$RemoteUsername, "/",
				desc$RemoteRepo, "/archive/", desc$RemoteSha, ".tar.gz"))
	}
	repository <- desc$Repository
	if (is.null(repository))
	{
		return(character(0))
	}
	if (grepl("^https?://", repository))
	{
		repos <- repository
	}
	else
	{
		repos <- repos[!is.na(repos) & grepl("^https?://", repos)]
		if (identical(repository, "CRAN") || !length(repos))
		{
			repos <- unique(c(repos, "https://cloud.r-project.org"))
		}
	}
	repos <- sub("/+$", "", repos)
	c(paste0(repos, "/src/contrib/", file),
		paste0(repos, "/src/contrib/Archive/", desc$Package, "/", file))
}

##@ltoDownload Utilities download the first of urls that exists
ltoDownload <- function(urls, quiet = FALSE)
{
	for (u in urls)
	{
		dest <- tempfile(fileext = ".tar.gz")
		ok <- tryCatch(utils::download.file(u, dest, mode = "wb",
				quiet = TRUE) == 0, error = function(e) FALSE,
			warning = function(w) FALSE)
		if (ok && file.exists(dest) && file.size(dest) > 0)
		{
			if (!quiet)
			{
				message("Downloaded ", u)
			}
			return(dest)
		}
		unlink(dest)
	}
	NULL
}

##@ltoSourceDescription Utilities Package and Version of a source folder or tarball
ltoSourceDescription <- function(source)
{
	if (dir.exists(source))
	{
		f <- file.path(source, "DESCRIPTION")
	}
	else
	{
		files <- utils::untar(source, list = TRUE)
		d <- grep("^[^/]+/DESCRIPTION$", files, value = TRUE)
		if (!length(d))
		{
			stop(source, " has no DESCRIPTION file", call. = FALSE)
		}
		ex <- tempfile()
		on.exit(unlink(ex, recursive = TRUE))
		utils::untar(source, files = d[1], exdir = ex)
		f <- file.path(ex, d[1])
	}
	if (!file.exists(f))
	{
		stop(source, " has no DESCRIPTION file", call. = FALSE)
	}
	read.dcf(f, fields = c("Package", "Version"))[1, ]
}

##@ltoCheckVersion Utilities stop if the source is older than the installed version
ltoCheckVersion <- function(source, installed, force = FALSE)
{
	if (source < installed && !force)
	{
		stop("the source is RSiena ", source, ", older than the installed ",
			"RSiena ", installed, ".\nThis would replace the installed ",
			"version by an older one. Use force = TRUE if you want that.",
			call. = FALSE)
	}
	invisible(TRUE)
}

##@ltoMakevars Utilities Makevars lines for link-time optimization
## As etc/Makeconf does when R was built with LTO (LTO_OPT set).
ltoMakevars <- function(jobs, windows, clang = FALSE)
{
	flag <- if (clang) "-flto" else paste0("-flto=", jobs)
	tools <- if (windows)
	{
		c("AR = $(BINPREF)gcc-ar", "NM = $(BINPREF)gcc-nm",
			"RANLIB = $(BINPREF)gcc-ranlib")
	}
	compile <- if (!windows)
	{
		## the Makeconf of R on Unix may not contain $(LTO) in the flags
		c("CFLAGS += $(LTO)", "CXXFLAGS += $(LTO)", "CXX17FLAGS += $(LTO)",
			"CXX20FLAGS += $(LTO)")
	}
	c("## link-time optimization (RSiena::install_lto)",
		paste("LTO =", flag), tools, compile,
		"SHLIB_LDFLAGS += $(CFLAGS)",
		"SHLIB_CXXLDFLAGS += $(CXXFLAGS)",
		"SHLIB_CXX17LDFLAGS += $(CXX17FLAGS)",
		"SHLIB_CXX20LDFLAGS += $(CXX20FLAGS)")
}

##@ltoOptFromMakeconf Utilities LTO_OPT of R's Makeconf ("" if not set)
ltoOptFromMakeconf <- function(makeconf = file.path(R.home("etc"),
		sub("^/", "", Sys.getenv("R_ARCH")), "Makeconf"))
{
	if (!file.exists(makeconf))
	{
		return("")
	}
	x <- grep("^LTO_OPT *=", readLines(makeconf, warn = FALSE), value = TRUE)
	if (!length(x))
	{
		return("")
	}
	trimws(sub("^LTO_OPT *=", "", x[1]))
}

##@rCmdConfig Utilities a value of R CMD config
rCmdConfig <- function(name)
{
	paste(tryCatch(system2(file.path(R.home("bin"), "R"),
			c("CMD", "config", name), stdout = TRUE, stderr = FALSE),
		error = function(e) ""), collapse = " ")
}
