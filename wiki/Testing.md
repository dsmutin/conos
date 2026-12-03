# Testing and test data

Required local check: `Rscript benchmarks/check.R`, after installation into `.Rlib`. It runs the native testthat suite against that local package. GitHub Actions covers R 4.4 and the current release; remote CI status is reported separately from local checks.

The bundled `small_panel.preprocessed` fixture has 59 retained cells and tests object access, graph construction, clustering and graph embedding. Additional tests cover SNN quantile settings and exact sparse coefficients, matrix plotting and Seurat v5 split-layer access.

Optional/full integration: `prepare.R`, `evaluate.R screen`, `evaluate.R validate`, `demo.R`, `plot-demo.py` and `snn-performance.R` in benchmarks/. The full author tutorial is larger than this pilot. The author demo panel supplies four samples and labels for BM1 only. These data cannot certify cross-donor biological preservation.

`R CMD build . --no-build-vignettes --no-manual` and `_R_CHECK_FORCE_SUGGESTS_=false R CMD check --no-manual --no-build-vignettes conos_1.5.4.tar.gz` inspect package structure, examples and tests. Optional unavailable suggested packages must be recorded rather than silently treated as checked.
