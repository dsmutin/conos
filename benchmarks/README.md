# Reproducible Conos development pilot

For the separate prepared-data RNA velocity and Markov fate experiment, see
[rna-velocity/REPORT.md](rna-velocity/REPORT.md) and its reproduction instructions.

Run commands from the repository root. This is the existing GPL-3 R/C++ package; the `/start-dev` workflow is adapted to native R tests rather than replacing it with a Python scaffold. `DESCRIPTION` remains the version source. Public documentation is in English. Pushes are permitted only on the fork's separate development branch.

## Installation and execution

A development conda specification is provided at `environment.yml`. Create it with `conda env create -f environment.yml` and activate `conos-dev`, then install the source and dependencies:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript benchmarks/install.R
Rscript benchmarks/check.R
Rscript benchmarks/smoke.R
Rscript benchmarks/prepare.R
Rscript benchmarks/evaluate.R screen
Rscript benchmarks/evaluate.R validate
Rscript benchmarks/snn-performance.R
Rscript benchmarks/demo.R
python benchmarks/plot-demo.py
```

The local run uses the host's R 4.4.2 and a project-specific library; creation of the conda environment is a portable alternative, not a separately validated environment. `CONOS_R_LIB` defaults to `.Rlib`, `CONOS_CACHE` to `benchmarks/cache`, and `CONOS_OUTPUT` to `benchmarks/output`. On this host `.Rlib` is a symlink to the private installation cache. Scripts add this library before the existing R libraries. Downloads, compiled objects, installed libraries, cached objects and bulky outputs are ignored by Git. Small inspected results are copied to `benchmarks/results/` for review.

Rebuilding dependencies can take longer than running the demo, particularly `leidenAlg` (bundled C/C++ libraries). The scripts use one BLAS/OpenMP thread and one Conos worker to make comparisons interpretable. R seeds are fixed; approximate-neighbor libraries and hardware differences may still affect exact results.

See [HYPOTHESES.md](HYPOTHESES.md) for all five experiments, endpoints, and the held-out split; [ALGORITHMS.md](ALGORITHMS.md) for commands, underlying algorithms, and current primary literature; [REPORT.md](REPORT.md) for observed results and limitations.

## Data provenance

`conosPanel` 1.0.0 is obtained from the author's [drat repository](https://kharchenkolab.github.io/drat/). It contains four 33,694-gene, 3,000-cell matrices: MantonBM1/2 and MantonCB1/2. [The Conos tutorial](https://github.com/kharchenkolab/conos/blob/main/doc/walkthrough.md) identifies these as a subset of the HCA bone-marrow/cord-blood panel. The author annotation file committed in `inst/extdata/cellannot.txt` labels BM1 only (3,000 cells, 13 classes); propagated labels in other samples are predictions, not independent truth.

A targeted local filename search over the workspace and home directory found no usable existing Conos/PBMC/pancreas dataset before cloning. The repository itself includes `small_panel.preprocessed` (59 retained cells) for smoke tests. The article's [data index](https://pklab.med.harvard.edu/peterk/conos/scripts/datasets/) lists 1k/3k HCA panels; our attempt to retrieve the 1k file returned an HTML anti-bot page with status 200, so it was rejected. The actual pilot uses the successfully loaded `conosPanel` matrices.

The [article methods](https://www.nature.com/articles/s41592-019-0466-z) additionally discuss tumor collections (including lung accessions E-MTAB-6149/E-MTAB-6653), pancreas collections and atlas applications. Those larger datasets are not downloaded or evaluated in this pilot.

The complete English mathematical syntheses are [Conos](reports/conos.md) and [RNA velocity](reports/rna-velocity.md). See [report rendering](reports/README.md) for offline HTML.
