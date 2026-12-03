# Shared initialization for scripts run from the project root.
lib <- Sys.getenv('CONOS_R_LIB', '.Rlib')
if (dir.exists(lib)) .libPaths(c(normalizePath(lib), .libPaths()))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(conosPanel))
cache <- Sys.getenv('CONOS_CACHE', 'benchmarks/cache')
out <- Sys.getenv('CONOS_OUTPUT', 'benchmarks/output')
dir.create(cache, recursive=TRUE, showWarnings=FALSE)
dir.create(out, recursive=TRUE, showWarnings=FALSE)
