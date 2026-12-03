source('benchmarks/session.R')
suppressPackageStartupMessages(library(conos, lib.loc=normalizePath(lib)))
testthat::test_dir('tests/testthat', stop_on_failure=TRUE)
