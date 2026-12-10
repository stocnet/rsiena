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
	repos = getOption("repos"), pgo = TRUE, force = FALSE, quiet = FALSE)
{
	ltoInstall(source = source, lib = lib, jobs = jobs, repos = repos,
		pgo = pgo, force = force, quiet = quiet)
}

##@ltoInstall Utilities install_lto, with extra flags and Makevars lines for
## the final build (dev/profile: -g and no stripping)
ltoInstall <- function(source = NULL, lib = NULL, jobs = NULL,
	repos = getOption("repos"), pgo = TRUE, force = FALSE, quiet = FALSE,
	extraFlags = character(0), extraMakevars = character(0))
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
		## at most 8: more parallel compiles gain little, most of the time
		## is in the link
		jobs <- parallel::detectCores()
		jobs <- if (is.na(jobs)) 2L else min(8L, max(1L, jobs - 1L))
	}
	jobs <- as.integer(jobs)
	if (length(jobs) != 1 || is.na(jobs) || jobs < 1)
	{
		stop("jobs must be a positive whole number")
	}
	on_windows <- .Platform$OS.type == "windows"
	clang <- !on_windows && grepl("clang", rCmdConfig("CXX"))
	if (pgo && clang)
	{
		## clang needs llvm-profdata for the profiles; not done here
		pgo <- FALSE
		if (!quiet)
		{
			message("Profile-guided optimization is only done with gcc; ",
				"installing with link-time optimization only.")
		}
	}

	## The user's own Makevars, kept in the Makevars files of the builds.
	oldMakevars <- tools::makevars_user()
	oldMakevars <- if (length(oldMakevars)) readLines(oldMakevars[1]) else
		character(0)
	oldEnv <- Sys.getenv(c("R_MAKEVARS_USER", "MAKEFLAGS"), unset = NA)
	on.exit(
		for (v in names(oldEnv))
		{
			if (is.na(oldEnv[[v]])) Sys.unsetenv(v)
			else do.call(Sys.setenv, as.list(oldEnv[v]))
		}, add = TRUE)
	Sys.setenv(MAKEFLAGS = paste0("-j", jobs))

	## Build in a copy of the source: with pgo the object files must have the
	## same paths in both builds, and a source folder stays clean.
	work <- tempfile("RSiena_lto_")
	dir.create(work)
	on.exit(unlink(work, recursive = TRUE), add = TRUE)
	bdir <- ltoCopySource(source, work)
	makevars <- function(extra = character(0), final = TRUE)
	{
		c(oldMakevars, ltoMakevars(jobs, windows = on_windows, clang = clang,
				extra = c(extra, if (final) extraFlags)),
			if (final) extraMakevars)
	}

	## The compiler output goes to log files, not to the console: in RStudio
	## on Windows, output that is not shown went to a pipe that was not read,
	## and make stopped when it was full (after about 64 KB, 166 files).
	logdir <- tempfile("RSiena_lto_log_")
	dir.create(logdir)
	if (!quiet)
	{
		ltoNote(paste0("Compiling with ", jobs, " jobs at the same time. ",
				"The compiler output is written to\n  ",
				normalizePath(logdir, winslash = "/"), "\nIf the computer is ",
				"idle for more than 10 minutes, look there for the last step."))
	}

	profileFlags <- character(0)
	if (pgo)
	{
		if (!quiet)
		{
			ltoNote(paste0("Profile-guided optimization (pgo = TRUE): ",
					"RSiena is compiled twice. In between, it runs a few short ",
					"estimations, so that the compiler learns which parts of ",
					"the code are used most.\nThis takes extra time: one more ",
					"build and time for training. The whole process can take ",
					"several minutes depending on your machine."))
		}
		pdir <- ltoFlagPath(file.path(work, "profile"))
		dir.create(pdir, showWarnings = FALSE)
		tlib <- file.path(work, "lib")
		dir.create(tlib)
		if (!quiet)
		{
			message("Step 1 of 3: building RSiena for the training.")
		}
		ok <- ltoBuild(bdir, tlib, makevars(c(paste0("-fprofile-generate=",
							pdir), "-fprofile-update=single"), final = FALSE),
				log = file.path(logdir, "1-training-build.log")) &&
			file.exists(file.path(tlib, pkgname, "DESCRIPTION"))
		if (ok)
		{
			if (!quiet)
			{
				message("Step 2 of 3: training (short estimations).")
			}
			ok <- ltoTrain(tlib) && length(list.files(pdir,
					pattern = "\\.gcda$", recursive = TRUE)) > 0
		}
		if (ok)
		{
			profileFlags <- c(paste0("-fprofile-use=", pdir),
				"-fprofile-partial-training", "-fprofile-correction",
				"-Wno-missing-profile")
		}
		else if (!quiet)
		{
			message("The training did not work; installing with link-time ",
				"optimization only.")
		}
	}

	## On Windows the DLL of a loaded package cannot be replaced.
	sameLib <- normalizePath(dirname(pkgpath), winslash = "/",
		mustWork = FALSE) == lib
	if (on_windows && sameLib && pkgname %in% names(getLoadedDLLs()))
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
		message(if (pgo) "Step 3 of 3: installing" else "Installing",
			" RSiena ", srcDesc[["Version"]], " from ", source, " into ", lib,
			" with link-time optimization", if (length(profileFlags))
			" and the training profile", " (", jobs, " jobs).",
			if (!pgo) "\nThis takes a few minutes.")
	}
	ltoBuild(bdir, lib, makevars(profileFlags),
		log = file.path(logdir, "3-install.log"), show = !quiet)
	after <- built()
	if (length(profileFlags) && (is.na(after) || identical(before, after)))
	{
		if (!quiet)
		{
			message("The build with the profile failed; installing with ",
				"link-time optimization only.")
		}
		ltoBuild(bdir, lib, makevars(),
			log = file.path(logdir, "3-install-lto-only.log"), show = !quiet)
		after <- built()
	}
	if (is.na(after) || identical(before, after))
	{
		stop("the installation failed; see the messages above and the log ",
			"files in ", normalizePath(logdir, winslash = "/"), ".",
			if (on_windows) " Rtools must be installed.")
	}
	if (!quiet)
	{
		message("Done. Restart R before you use RSiena again.")
	}
	invisible(lib)
}

##@ltoCopySource Utilities copy a source folder or unpack a tarball into work
## Returns the folder of the package source.
ltoCopySource <- function(source, work)
{
	dest <- file.path(work, "src")
	dir.create(dest)
	if (dir.exists(source))
	{
		skip <- c(".git", ".github", "dev", "docs", "pkgdown", "revdep")
		entries <- list.files(source, all.files = TRUE, no.. = TRUE)
		entries <- entries[!entries %in% skip]
		ok <- file.copy(file.path(source, entries), dest, recursive = TRUE,
			copy.date = TRUE)
		if (!all(ok))
		{
			stop("could not copy ", source, call. = FALSE)
		}
		return(dest)
	}
	utils::untar(source, exdir = dest)
	top <- list.dirs(dest, recursive = FALSE)
	if (length(top) != 1)
	{
		stop(source, " is not a package tarball", call. = FALSE)
	}
	top
}

##@ltoBuild Utilities R CMD INSTALL of folder bdir into lib with these Makevars
## R CMD INSTALL with all output in the file log. Not install.packages: with
## quiet = TRUE, in RStudio on Windows, its output went to a pipe that was not
## read, and the build stopped when the pipe was full.
## show: print the end of the log if the build fails.
ltoBuild <- function(bdir, lib, makevarsLines, log, show = FALSE)
{
	makevars <- tempfile("Makevars_lto_")
	writeLines(makevarsLines, makevars)
	on.exit(unlink(makevars))
	Sys.setenv(R_MAKEVARS_USER = makevars)
	rcmd <- file.path(R.home("bin"),
		if (.Platform$OS.type == "windows") "R.exe" else "R")
	status <- tryCatch(system2(rcmd, c("CMD", "INSTALL", "--preclean",
				paste0("--library=", shQuote(lib)), shQuote(bdir)),
			stdout = log, stderr = log), error = function(e) 1L)
	ok <- identical(as.integer(status), 0L)
	if (!ok && show && file.exists(log))
	{
		message("The build failed. The end of its output (", log, "):\n",
			paste(utils::tail(readLines(log, warn = FALSE), 25),
				collapse = "\n"))
	}
	ok
}

##@ltoTrain Utilities run ltoTraining with the RSiena in tlib, in another R
ltoTrain <- function(tlib)
{
	script <- tempfile(fileext = ".R")
	on.exit(unlink(script))
	writeLines(c(paste0("library(", pkgname, ", lib.loc = ",
				deparse(normalizePath(tlib, winslash = "/")), ")"),
			"train <- ", deparse(ltoTraining), "train()"), script)
	rscript <- file.path(R.home("bin"),
		if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
	status <- tryCatch(system2(rscript, c("--vanilla", shQuote(script)),
			stdout = FALSE, stderr = FALSE), error = function(e) 1L)
	identical(as.integer(status), 0L)
}

##@ltoTraining Utilities the estimations run for profile-guided optimization
## Run in a separate R with the instrumented RSiena attached. Uses other
## effects and seeds than the timings in dev/CHANGES_robert.md 21.
ltoTraining <- function()
{
	old <- setwd(tempdir())
	on.exit(setwd(old))
	run <- function(expr)
	{
		invisible(utils::capture.output(suppressMessages(suppressWarnings(
						expr))))
	}
	## data and effect names written so that R CMD check sees no
	## undefined variables (the function runs in a separate R)
	s501 <- RSiena::s501
	s502 <- RSiena::s502
	s503 <- RSiena::s503
	net <- sienaDependent(array(c(s501, s502, s503), dim = c(50, 50, 3)))
	alc <- coCovar(RSiena::s50a[, 1])
	dat <- sienaDataCreate(net, alc)
	eff <- getEffects(dat)
	eff <- includeEffects(eff, "transTrip", "transRecTrip", "outAct", "inPop",
		character = TRUE, verbose = FALSE)
	eff <- includeEffects(eff, "egoX", "altX", "simX", interaction1 = "alc",
		character = TRUE, verbose = FALSE)
	## method of moments: phases 1 to 3, scores and derivatives
	run(siena(dat, eff, control_algo = set_algorithm_saom(seed = 11,
				nsub = 2, n3 = 100), batch = TRUE, silent = TRUE))
	## maximum likelihood
	run(siena(dat, eff, control_algo = set_algorithm_saom(maxlike = TRUE,
				seed = 12, nsub = 1, n3 = 20), batch = TRUE, silent = TRUE))
	## Bayesian estimation, 4 groups of 25 actors
	set.seed(13)
	groups <- list()
	for (half in list(1:25, 26:50))
	{
		for (w in list(c(1, 2), c(2, 3)))
		{
			m <- list(s501, s502, s503)
			nn <- sienaDependent(array(c(m[[w[1]]][half, half],
						m[[w[2]]][half, half]), dim = c(25, 25, 2)))
			groups[[length(groups) + 1]] <- sienaDataCreate(nn)
		}
	}
	gd <- sienaGroupCreate(groups)
	eg <- getEffects(gd)
	eg <- setEffect(eg, "density", character = TRUE, random = TRUE,
		verbose = FALSE)
	eg <- setEffect(eg, "recip", character = TRUE, random = TRUE,
		verbose = FALSE)
	eg <- setEffect(eg, "transTrip", character = TRUE, verbose = FALSE)
	run(multi_siena(data = gd, effects = eg,
			control_algo = set_algorithm_saom(prML = 2, seed = 14),
			control_mcmc = set_algorithm_mcmc(nprewarm = 2, nwarm = 3,
				nmain = 6, initgainGroupwise = 0),
			priorMu = c(3, -2, 2), priorSigma = diag(c(1, 0.25, 0.25)),
			priorKappa = 0.1, reductionFactor = 0.1, saveFreq = 0))
	invisible(TRUE)
}

##@ltoFlagPath Utilities a path that can be used in a compiler flag
ltoFlagPath <- function(path)
{
	if (.Platform$OS.type == "windows")
	{
		dir.create(path, showWarnings = FALSE)
		path <- utils::shortPathName(path)
	}
	gsub("\\\\", "/", path)
}

##@ltoNote Utilities a message in color where the console shows colors
ltoNote <- function(text)
{
	message(colorLines(text, "cyan", consoleColor(stderr())))
}

##@ltoSourceUrls Utilities where the source of an installed RSiena can be found
## desc: its packageDescription. GitHub (remotes, pak, devtools) by commit;
## otherwise the repository it came from (Repository field), current version
## and archive. Nothing for an installation from a local folder or tarball.
ltoSourceUrls <- function(desc, repos = getOption("repos"))
{
	version <- desc$Version
	tarball <- paste0(desc$Package, "_", version, ".tar.gz")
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
	c(paste0(repos, "/src/contrib/", tarball),
		paste0(repos, "/src/contrib/Archive/", desc$Package, "/", tarball))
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
## As etc/Makeconf does when R was built with LTO (LTO_OPT set); extra:
## more flags for compiling and linking (profile-guided optimization).
ltoMakevars <- function(jobs, windows, clang = FALSE, extra = character(0))
{
	flag <- paste(c(if (clang) "-flto" else paste0("-flto=", jobs), extra),
		collapse = " ")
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

##@rCmdConfig Utilities a value of R CMD config
rCmdConfig <- function(name)
{
	paste(tryCatch(system2(file.path(R.home("bin"), "R"),
			c("CMD", "config", name), stdout = TRUE, stderr = FALSE),
		error = function(e) ""), collapse = " ")
}
