\name{install_lto}
\alias{install_lto}
\title{Reinstall RSiena from source with link-time and profile-guided
  optimization}
\description{
  Compiles and installs RSiena from source with link-time optimization
  (LTO) and profile-guided optimization (PGO). This makes estimation about
  15 to 20\% faster for networks of 50 actors and about 5\% for 300 actors.
  The results are the same.
}
\usage{
install_lto(source = NULL, lib = NULL, jobs = NULL,
            repos = getOption("repos"), pgo = TRUE, force = FALSE,
            quiet = FALSE)
}
\arguments{
  \item{source}{\code{NULL} (the default) to install again the version of
    RSiena that is loaded now (see Details), or the path of an RSiena source
    package: a \code{.tar.gz} file or a folder, for example a clone of the
    GitHub repository.}
  \item{lib}{The library to install into. The default is the library of
    the RSiena that is loaded now, so that it is replaced.}
  \item{jobs}{The number of files compiled at the same time. The default is
    the number of cores minus one, but at most 8.}
  \item{repos}{The repositories to look in for the source of an RSiena
    that was installed from CRAN, as in \code{\link[utils]{install.packages}}.
    \url{https://cloud.r-project.org} is also tried.}
  \item{pgo}{If \code{TRUE} (the default), also use profile-guided
    optimization (see Details). This takes one more build and about half a
    minute of training. With \code{FALSE}, only link-time optimization.}
  \item{force}{If \code{TRUE}, also install a source that is older than the
    RSiena that is loaded now.}
  \item{quiet}{If \code{TRUE}, show less output.}
}
\details{
  With LTO the compiler optimizes the whole package at once, not each source
  file on its own. For example, it can inline small functions from other
  files.

  With PGO (\code{pgo = TRUE}) the function compiles RSiena twice. The first
  build counts how often each part of the code is used. With it, the
  function runs a few short estimations in a separate R process: the method
  of moments, maximum likelihood and \code{\link{multi_siena}} for a
  network of 50 actors. The second build, which is installed, uses these
  counts: for example, it arranges the code so that the most frequent
  branches are the fastest. Code that the training does not use is
  optimized as without PGO, so models with behavior variables or several
  networks also become faster; in the timings below they did not need to
  be part of the training. PGO is only done with the gcc compiler (Rtools
  on Windows, usually also Linux). If a step of PGO fails, the function
  installs with LTO only.

  You need the tools to compile packages from source: Rtools on Windows,
  the Xcode Command Line Tools and gfortran on macOS (see
  \url{https://mac.r-project.org/tools/}), and a compiler on Linux.
  Compiling takes a few minutes.

  With \code{source = NULL}, the function downloads the source of the
  version that is loaded now:
  \itemize{
    \item installed from GitHub (with \code{remotes}, \code{pak} or
      \code{devtools}): the same commit from GitHub;
    \item installed from CRAN: the same version from CRAN, also if CRAN has
      a newer version (then from the archive of CRAN);
    \item installed from another repository, such as R-universe: the same
      version from that repository.
  }
  An RSiena that was installed from a local folder or tarball has no
  record of where its source is. Then the function stops, and you give the
  path of the source as \code{source}.

  The function stops, before it compiles anything, if the source is an
  older version than the RSiena that is loaded now, unless
  \code{force = TRUE}.

  The function compiles in a temporary copy of the source, with
  \code{R CMD INSTALL --preclean}, so a source folder stays as it is. It
  writes the settings for LTO and PGO (the settings that R's
  \file{Makeconf} uses when R itself was built with LTO, which is usually
  not the case for the R installers from CRAN) to a temporary Makevars file
  and passes it with the environment variable \code{R_MAKEVARS_USER}. Your
  own Makevars file (\code{tools::makevars_user()}) is copied into it first.
  Nothing is written to your home folder.

  On Windows the compiled code of a loaded package cannot be replaced, so
  the function first unloads the compiled code of RSiena.
  Restart R after the installation, before you use RSiena again.

  Rarely, the build tool \code{make} hangs when it compiles many files at
  the same time (seen on Windows with 23 jobs): nothing happens any more
  and the computer is idle. The function prints what to do then: end the
  process \code{make}, stop the function, and run it again with a smaller
  \code{jobs}.

  Timings on one Windows computer with gcc 14 (RSiena 1.7.1), compared with
  the normal build: the method of moments 18\% faster (50 actors) and 6 to
  8\% (300 actors), maximum likelihood 24\%, \code{\link{multi_siena}}
  25\%, a network with a behavior variable 19\%, and two networks 14\%
  (compared with LTO alone). Part of this, 2 to 6\%, also comes with the
  normal build of RSiena 1.7.1 on processors with AVX2.
  The estimates were identical to those of the normal build. On other
  platforms, the results can differ in the last digits. This is because
  the compiler can combine floating point operations in a different way.
  The function has not been tested on macOS and Linux.
}
\value{
  The library, invisibly. The function stops with an error if the
  installation failed.
}
\author{Robert Krause}
\seealso{\code{\link[utils]{install.packages}}}
\examples{
\dontrun{
## install the RSiena that is loaded now again, with LTO and PGO
install_lto()
## from a clone of the GitHub repository
install_lto("C:/Users/me/Documents/GitHub/rsiena")
## then restart R
}
}
\keyword{utilities}
