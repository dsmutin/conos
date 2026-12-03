# Conos installation and five-hypothesis pilot

Run date: 2026-12-03. Fork base: `e656464d7063550340647f11230ce066cddf3868` (Conos 1.5.4). Development branch: `dev/conos-modern-r-benchmark` in `dsmutin/conos`.

## Outcome

Conos installs and runs on the full 12,000-cell author demo. The strongest verified improvement is a mathematically equivalent sparse SNN kernel: **15.8× faster** at 6,000 cells in the controlled kernel benchmark, with **30.6× fewer total allocated bytes**. This is not a measured 15.8× acceleration of the whole package. Four biological-quality hypotheses did not establish the predefined substantial improvement on held-out labels. Keep the default graph settings.

The pilot retains the R/C++ package and GPL-3 license. `/start-dev` supplied portable agent rules, a checklist, local wiki, dev-branch isolation and CI; its new-Python-package scaffold was not applied to this existing R package. The fork wiki remote was unavailable, so wiki pages are stored in the repository.

## Installation and compatibility

- Native C++ code compiled without source changes using GCC 13.3 and Rcpp 1.1.0 / RcppArmadillo 15.2.2.1 / RcppEigen 0.3.4.0.2.
- R 4.4.2 + Matrix 1.7-1 + igraph 2.2.1: **34 test assertions passed**, no failures. Two test warnings concern absent optional Seurat `scale.data` layers; fallback to normalized data is tested.
- R 4.5.3 + Matrix 1.7-4: Conos was rebuilt under this R version; the same **34 assertions passed**. Other dependencies were reused from the R 4.4 library and loaded successfully; this is not a clean rebuild of every dependency under R 4.5.
- `R CMD build` and `R CMD check --no-manual --no-build-vignettes`: **0 errors, 0 warnings, 2 NOTEs**. The notes list unavailable optional suggested packages (`entropy`, `org.Mm.eg.db`, `p2data`, `PMA`, `rmumps`) and the 15.5 MB installed size, mostly the compiled library. See [check log](results/R-CMD-check.log).
- GitHub Actions configuration covers R 4.4 and the current release. Local results above do not imply that remote CI has completed. The conda specification is supplied but its creation was not independently tested.

Dependencies installed in a private project library include sccore 1.0.8, N2R 1.0.5, leidenAlg 1.1.8, pagoda2 1.0.15 and conosPanel 1.0.0. Exact observed package versions and session details are in [results](results/).

Confirmed and fixed defects:

1. SNN expanded a scalar quantile into a vector and then used it in a scalar R condition. The original class fails with `'length = 2' in coercion to 'logical(1)'`.
2. An ordinary embedding matrix has both `matrix` and `array` classes. The original plot condition fails with `the condition has length > 1`; use `is.matrix()`.
3. Seurat v5 split assay layers cannot be read with the old single-layer accessor. Matching layers are joined on a local assay copy, with original cell order preserved. Incomplete active-assay cell coverage now raises an explicit error. Metadata clustering extracts a named column rather than factoring a data frame.
4. SNN's `pmax(1, quantile_difference)` never stretched its [0,1] overlap weights correctly. The documented quantile mapping now reaches [0,1], with defined constant/empty cases. Historical intersection/minimum-degree coefficients are retained; they are not silently replaced with true Jaccard coefficients.
5. The SNN denominator allocated a dense all-pairs matrix. It now evaluates degrees only at stored candidate edges. The optimization does not change overlap coefficients.

## Data and minimum run

`conosPanel` provides four 33,694-gene × 3,000-cell HCA matrices: MantonBM1/2 (bone marrow) and MantonCB1/2 (cord blood). All 12,000 cells remained in this run. The author's annotation file labels BM1's 3,000 cells in 13 classes; no reference labels exist here for the other three samples. Download/source details are in [README.md](README.md).

Preprocessing uses Pagoda2, 2,000 overdispersed genes and 40 PCs, with sample-level tSNE/largeVis disabled. Each fresh graph uses pairwise PCA, angular mNN, `k=15`, `k.self=10`, and default local weight 0.1. The seed-11 baseline has **152,255 edges**, one connected component, and **13 Leiden communities**. A graph-based largeVis layout with 10 million edge updates supplies the figure; it is descriptive, not a quality metric. Native PDF output and exported-coordinate Python rendering avoid the host R 4.4 graphics modules' missing `libtiff.so.5` dependency for PNG.

![Conos demo](results/conos-panel-demo.png)

## Biological-quality experiments

The complete protocol and acceptance criterion were written in [HYPOTHESES.md](HYPOTHESES.md). Graph construction sees no labels. A stratified 30% outer split is reserved. Screening uses the other labels with three seeds and a 20% reference-label fraction; the highest mean macro-F1 alternative is then evaluated on the reserved cells with three new seeds. Expression remains visible in this transductive task. Missing predictions count as errors, and zero-mass diffusion rows are treated as unassigned.

All rows below use 12,000-cell graphs. ARI uses fixed-resolution Louvain communities, not Leiden resolution tuned against reference labels. Figures show seed variability, not uncertainty across independent donors.

| Hypothesis / screening arm | Mean macro-F1 | Mean ARI | Interpretation |
|---|---:|---:|---|
| Baseline | 0.91967 | 0.68295 | Reference |
| H1: legacy SNN weights, with only compatibility/identical sparse calculation fixed | 0.92601 | 0.70703 | Small tuning improvement; not the selected winner |
| H1: corrected SNN quantile weights | 0.91907 | 0.78415 | Better tuning clustering agreement, essentially unchanged label-transfer F1; no held-out confirmation for this arm |
| H2: sample-specific centering | 0.91963 | 0.61426 | No macro-F1 improvement; clustering agreement worse |
| H3: rank-aware HVG consensus | 0.86984 | 0.62055 | About 0.050 lower F1; reject this particular selector |
| H4: local edge weight 1 instead of 0.1 | 0.92781 | 0.70246 | Selected by mean tuning F1 |

H1 compares three settings within one hypothesis. H5 is the separate equivalent-kernel experiment below; there are five hypotheses total.

**Outer validation:** baseline macro-F1 **0.90268 ± 0.00396** versus H4 **0.90415 ± 0.01816** (mean ± seed SD). Paired changes are **+0.01610, +0.00128, −0.01299**, averaging **+0.00147**, far below the predefined +0.02 threshold. Accuracy is slightly worse (0.93953 → 0.93580); ARI rises modestly (0.65556 → 0.67048). Stronger local edges also reduce cross-batch weight from 0.62434 to 0.26137. An improvement within BM1 cannot establish better integration across donors.

Per-class effects are mixed. For example, DC F1 rises at seeds 44/55 but falls at 66; “dying cells” worsens in two seeds, and NK worsens in all three. No tested quality change merits a new default. The rank-aware selector remains an experimental benchmark override and is not added to the public API.

![Quality comparison](results/quality-comparison.png)

## H5: identical sparse SNN calculation

Fixed-seed synthetic sparse neighborhoods isolate the denominator calculation; they do not supply biological evidence. Each size compares the full coefficients at tolerance `1e-14`, then measures five timings per method and an R allocation profile.

| Cells per side | Dense median | Sparse median | Speedup | Total allocation, dense → sparse |
|---:|---:|---:|---:|---:|
| 1,000 | 0.084 s | 0.026 s | 3.2× | 81.2 → 12.8 MiB |
| 3,000 | 0.946 s | 0.096 s | 9.9× | 658.9 → 40.9 MiB |
| 6,000 | 2.941 s | 0.186 s | 15.8× | 2,555.6 → 83.5 MiB |

At 6k, the largest single allocation falls from 274.7 to 13.4 MiB. Total allocation is cumulative bytes from Rprofmem, **not peak RSS**. The common sparse matrix product still has a density-dependent cost; the optimization removes the dense denominator, not every possible quadratic operation. Full graph timings around 15–17 seconds include other work and are not a controlled end-to-end old/new speed comparison.

## Relation to current methods

[ALGORITHMS.md](ALGORITHMS.md) explains the commands and current primary literature: scVI/scANVI-style generative models, scPoli's sample representations, scCRAFT's topology-preserving objective, scDecorr's self-supervised representation learning, and scIB-E's within-type conservation metrics. These alternatives were researched, not executed in this pilot. No universal SOTA ranking or Conos superiority is claimed.

The most useful next research step is a multi-donor annotated benchmark that tests within-type structure and populations absent from some samples. A nonlinear representation or locally adaptive correspondence weighting is more substantive than simply increasing alignment strength. Such changes require a separate experiment; the present results do not validate them. Retain the proven compatibility and sparse-computation fixes, and preserve the default integration settings.
