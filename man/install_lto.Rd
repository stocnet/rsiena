\name{install_lto}
\alias{install_lto}
\title{Reinstall RSiena from source with link-time optimization}
\description{
  Compiles and installs RSiena from source with link-time optimization
  (LTO), which makes the estimation about 6 to 11\% faster.
  The results are the same.
}
\usage{
install_lto(source = NULL, lib = NULL, jobs = NULL,
            repos = getOption("repos"), force = FALSE, quiet = FALSE)
}
\arguments{
  \item{source}{\code{NULL} (the default) to install again the version of
    RSiena that is loaded now (see Details), or the path of an RSiena source
    package: a \code{.tar.gz} file or a folder, for example a clone of the
    GitHub repository.}
  \item{lib}{The library to install into. The default is the library of
    the RSiena that is loaded now, so that it is replaced.}
  \item{jobs}{The number of files compiled at the same time. The default is
    the number of cores minus one.}
  \item{repos}{The repositories to look in for the source of an RSiena
    that was installed from CRAN, as in \code{\link[utils]{install.packages}}.
    \url{https://cloud.r-project.org} is also tried.}
  \item{force}{If \code{TRUE}, also install a source that is older than the
    RSiena that is loaded now.}
  \item{quiet}{If \code{TRUE}, show less output.}
}
\details{
  With LTO the compiler optimizes the whole package at once, not each source
  file on its own. For example, it can inline small functions from other
  files.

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

  The function installs with \code{R CMD INSTALL --preclean}.
  If R itself was built with LTO (\code{LTO_OPT} is set in R's
  \file{Makeconf}), it adds \code{--use-LTO}. Otherwise, which is the usual
  case for the R installers from CRAN, it writes the same settings to a
  temporary Makevars file and passes it with the environment variable
  \code{R_MAKEVARS_USER}. Your own Makevars file
  (\code{tools::makevars_user()}) is copied into it first.
  Nothing is written to your home folder.

  On Windows the compiled code of a loaded package cannot be replaced, so
  the function first unloads the compiled code of RSiena.
  Restart R after the installation, before you use RSiena again.

  The timings were made on Windows with gcc (RSiena 1.7.1):
  6\% faster for the method of moments with 300 actors, 8 to 9\% for the
  method of moments and maximum likelihood with 50 actors, and 11\% for
  \code{\link{multi_siena}}.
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
## install the RSiena that is loaded now again, with LTO
install_lto()
## from a clone of the GitHub repository
install_lto("C:/Users/me/Documents/GitHub/rsiena")
## then restart R
}
}
\keyword{utilities}
