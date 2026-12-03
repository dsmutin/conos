# Run from the repository root; set CONOS_R_LIB to isolate the installation.
lib <- Sys.getenv('CONOS_R_LIB', '.Rlib')
dir.create(lib, recursive=TRUE, showWarnings=FALSE)
lib <- normalizePath(lib)
.libPaths(c(lib, .libPaths()))
options(timeout=300, repos=c(CRAN='https://cloud.r-project.org',
                           kharchenko='https://kharchenkolab.github.io/drat/'))
if (!requireNamespace('BiocManager', quietly=TRUE)) install.packages('BiocManager', lib=lib)
desc <- read.dcf('DESCRIPTION')
deps <- tools::package_dependencies('conos', db=desc, which=c('Depends','Imports','LinkingTo'))[[1]]
deps <- setdiff(deps, c('R', rownames(installed.packages())))
if (length(deps)) BiocManager::install(deps, lib=lib, ask=FALSE, update=FALSE, Ncpus=4)
for (p in c('conosPanel','testthat')) {
  if (!requireNamespace(p, quietly=TRUE)) install.packages(p, lib=lib)
}
Sys.setenv(R_LIBS=paste(.libPaths(), collapse=.Platform$path.sep))
status <- system2(file.path(R.home('bin'), 'R'), c('CMD','INSTALL','-l', shQuote(lib),'.'))
stopifnot(status == 0L)
writeLines(capture.output(sessionInfo()), file.path(lib,'installation-session.txt'))
