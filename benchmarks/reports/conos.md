# Conos on modern R: integration graphs, five hypotheses, and a verified sparse speedup

Prepared 4 December 2026. Package version 1.5.4; fork development branch `dev/conos-modern-r-benchmark`. This report separates implemented fixes, measured results, and literature-based future directions.

## Executive summary

Conos installs and runs on modern R and the author's complete 12,000-cell `conosPanel` demonstration. Compatibility fixes address scalar/vector conditions, ordinary matrix embeddings, and Seurat v5 split layers. The native package passes 34 assertions under both R 4.4.2 and R 4.5.3. R CMD check reports **0 errors, 0 warnings and 2 NOTEs** under the tested setup.

Five hypotheses were evaluated: four aimed at biological quality, one at an equivalent sparse calculation. No tested quality change established the predefined substantial held-out improvement. Increasing local-edge strength gave only **+0.00147 mean macro-F1**, below the declared +0.02 threshold, with mixed effects across seeds and cell types. Retain the default integration settings.

The positive implementation result is specific and substantial: computing the SNN denominator only at sparse candidate edges gives a **15.8× kernel speedup** at 6,000 cells and **30.6× fewer cumulative allocated bytes**, with identical overlap coefficients to tolerance 1e−14. This is not a measured 15.8× acceleration of the entire package.

## 1. What Conos does

Conos links cells across related single-cell datasets through multiple plausible sample correspondences. Vertices are cells; weighted edges represent within-sample neighborhoods and cross-sample matches. Communities identify recurrent populations, diffusion transfers reference annotations, and graph embeddings visualize the result. It builds an integration graph rather than automatically supplying a globally batch-corrected expression matrix. [Barkas et al., Nature Methods, 2019](https://www.nature.com/articles/s41592-019-0466-z)

This distinction matters for interpretation. Good-looking UMAP mixing is not proof of preserved biological states. Donor composition, disease and technology may be confounded. Increasing alignment strength can join unrelated populations when one sample lacks a counterpart. Raw counts, normalized expression, graph edges, and layout coordinates serve different purposes and should remain distinct.

## 2. Data and installation are sufficient for a real demonstration

`conosPanel` 1.0.0 contains four sparse gene-by-cell matrices: MantonBM1/2, from bone marrow, and MantonCB1/2, from cord blood. Each has 33,694 genes and 3,000 cells. We retained all 12,000 cells. The author's annotation file covers BM1's 3,000 cells in 13 classes; the other three samples have no reference labels in this pilot. Propagated labels there are predictions, not validation truth. Provenance is documented in the [reproduction guide](../README.md) and [input inventory](../results/data-inventory.csv).

A filename search found no suitable pre-existing larger dataset before this work. The repository's small preprocessed panel supports smoke tests. An article-linked 1k panel returned an HTML challenge page and was rejected; the successful analysis uses the actual loaded `conosPanel` package, rather than assuming an HTTP 200 response is a valid dataset. Tumor, pancreas and other article collections were reviewed but not benchmarked.

### Compatibility and checks

Native C++ compiled using GCC 13.3 and modern Rcpp dependencies without C++ source changes. The tested project library includes Matrix 1.7-1, igraph 2.2.1, sccore 1.0.8, N2R 1.0.5, leidenAlg 1.1.8 and pagoda2 1.0.15 under R 4.4.2. Conos and Matrix 1.7-4 were rebuilt under R 4.5.3; other successfully loaded dependencies were reused from the R 4.4 library. This is not a clean rebuild of the entire dependency tree under R 4.5.

Both versions pass **34 assertions**. Two test warnings concern absent optional Seurat scale-data layers and exercise the normalized-data fallback. R CMD build/check yields zero errors and warnings; its two NOTEs concern unavailable optional suggested packages and the 15.5 MB installed size, largely the compiled library. The [check log](../results/R-CMD-check.log), [package versions](../results/package-versions.csv), and [R 4.5 session](../results/sessionInfo-R4.5.3.txt) record the actual environment. A portable conda specification exists but was not independently created and tested. Remote CI completion is not inferred from local results.

Implemented fixes are:

1. SNN quantile input no longer reaches a scalar condition as a length-two vector.
2. Embedding checks use `is.matrix()` instead of a potentially length-two class comparison.
3. Seurat v5 matching split assay layers are joined on a local copy. Cell order is preserved and incomplete active-assay coverage is rejected explicitly. Cluster metadata is extracted as a named column rather than factoring a data frame.
4. Quantile stretching correctly maps overlap weights to [0,1], with defined empty/constant cases. This changes previously broken stretching behavior and should not be confused with the mathematically identical sparse-denominator optimization.
5. The dense all-pairs SNN denominator is replaced by stored-edge evaluation.

The project remains the existing GPL-3 R/C++ package. `/start-dev` was adapted to its native testing and package structure. Work is isolated in the fork's development branch; no upstream/default-branch push is required.

## 3. Mathematics behind graph construction

### Pair-specific expression coordinates

Pagoda2 preprocessing normalizes expression and identifies overdispersed genes. For a sample pair A/B, Conos selects pair-relevant common genes and obtains separate truncated-SVD gene-loading matrices. The pair basis interleaves their columns:

\[
L_{AB}=\operatorname{interleave}(L_A,L_B),\qquad
Z_A=(\widetilde X_A-\mu)L_{AB},\qquad
Z_B=(\widetilde X_B-\mu)L_{AB}.
\]

With 40 requested components, the ordinary pairwise PCA path requests approximately half from each sample before concatenation. This is a concatenated pair-specific linear basis, not one pooled PCA, nor a neural latent representation. Default centering uses a common cell-count-weighted mean. Separate centering is an available alternative, but may remove genuine composition differences along with technical shifts. Variance scaling and gene selection also affect the resulting matches. The implementation is in [R/conos.R](../../R/conos.R).

### Cross-sample reciprocal neighbors

Approximate neighbor search runs in both directions. Let \(a_{ij}\) and \(b_{ji}\) denote directional similarities, with zero outside the candidate neighbor lists. Mutual-neighbor matching gives

\[
w_{ij}^{AB}=\sqrt{a_{ij}b_{ji}},
\]

so an edge survives only when both directions support it. The NN union alternative uses their average and permits one-sided links. Angular distances become \(\max(0,\mathrm{cor.base}-d_{ij})\); L2 distances use \(\exp(-d_{ij}/\sigma)\). Small weights are removed. A larger candidate list can be pruned back toward the requested degree, improving coverage but potentially admitting wrong matches.

Within-sample edges are combined with cross-sample edges:

\[
W=W_{\mathrm{cross}}+\lambda_{\mathrm{local}}W_{\mathrm{within}},
\qquad \lambda_{\mathrm{local}}=0.1\ \text{by default}.
\]

Increasing local weight protects within-sample neighborhoods but can also preserve batch separation. This trade-off cannot be settled by batch mixing alone.

### Shared-neighbor overlap and the sparse optimization

For candidate edge \((i,j)\), the historical coefficient is

\[
s_{ij}=\frac{|N_i\cap N_j|}{\min(|N_i|,|N_j|)}.
\]

It is an overlap coefficient, **not Jaccard**: Jaccard would divide by \(|N_i\cup N_j|\). We retain the historical definition. Corrected quantile stretching is

\[
\widetilde s_{ij}=\operatorname{clip}_{[0,1]}
\left(\frac{s_{ij}-q_{\mathrm{low}}}{q_{\mathrm{high}}-q_{\mathrm{low}}}\right),
\]

with explicit degenerate-case handling. The former denominator floor at 1 prevented the intended stretching of [0,1] weights.

Previously, the degree denominator was expanded into a dense matrix for every cross-product pair, despite a sparse overlap matrix. The new implementation looks up the two degrees only for stored sparse entries. The denominator stage therefore uses work/storage proportional to stored candidates instead of a dense \(n_A n_B\) array. The common sparse overlap product still has a density-dependent cost; the whole SNN procedure is not claimed to be unconditionally linear.

### Communities and label diffusion

Leiden communities cluster the weighted graph, not the two-dimensional display. Resolution controls granularity. For fixed reference labels, diffusion repeatedly propagates weighted label information across neighbors while preserving initial seeds under the default behavior. A generic harmonic formulation illustrates the principle:

\[
F_U=P_{UU}F_U+P_{UL}Y_L,
\qquad F_U=(I-P_{UU})^{-1}P_{UL}Y_L,
\quad P=D^{-1}W.
\]

The actual implementation uses iterative C++ diffusion with its fading/convergence options; this equation is the idealized boundary-value interpretation, not a claim that every option explicitly computes this inverse. Reported uncertainty is \(1-\max_k F_{ik}\) after label-distribution normalization. It is not automatically a calibrated error probability. Disconnected cells and populations absent from the reference need explicit handling.

Conos also supports descriptive marker discovery and sample-by-cell-type pseudobulk differential expression. The latter requires raw counts and actual biological replication; thousands of cells cannot replace independent donors.

## 4. The complete author demonstration runs

Each sample uses 2,000 overdispersed genes and 40 PCs. The integration uses pairwise PCA, angular mNN, k = 15, k.self = 10 and local weight 0.1. The seed-11 graph contains **152,255 edges**, one connected component and **13 Leiden communities**. The graph layout is descriptive and was not used as a quality endpoint.

![Conos author panel integration](../results/conos-panel-demo.png)

R's local PNG backend had a missing `libtiff.so.5` dependency. Native PDF output and Python rendering of exported coordinates provide the figures; this workaround does not alter graph results.

## 5. Five hypotheses: four quality tests and one equivalent-kernel test

The [predefined protocol](../HYPOTHESES.md) reserves a stratified 30% BM1 outer label split. Graphs see expression but no labels. Screening uses the remaining labels, a 20% reference-label fraction, and three seeds. The alternative with the highest screening macro-F1 is assessed on the reserved cells using three new seeds. Missing predictions count as errors. All graph arms contain 12,000 cells; fixed-resolution Louvain supplies comparable ARI scores. The descriptive demo's Leiden count is a separate output.

For class k, \(F1_k=2\,\mathrm{precision}_k\mathrm{recall}_k/(\mathrm{precision}_k+\mathrm{recall}_k)\); macro-F1 averages classes equally, preventing large classes from dominating the endpoint. ARI evaluates clustering agreement. These measures answer different questions.

| Hypothesis / screening arm | Macro-F1 | ARI | Screening interpretation |
|---|---:|---:|---|
| Baseline | 0.91967 | 0.68295 | Reference |
| H1: legacy SNN weights | 0.92601 | 0.70703 | Small F1 gain |
| H1: corrected quantile SNN | 0.91907 | 0.78415 | Better ARI; F1 unchanged |
| H2: sample-specific centering | 0.91963 | 0.61426 | No F1 improvement |
| H3: rank-aware HVG consensus | 0.86984 | 0.62055 | Worse F1 |
| H4: local weight 1 rather than 0.1 | 0.92781 | 0.70246 | Selected by screening F1 |

H1's two alternatives are part of one hypothesis; H5 is the kernel experiment below. A tuning ARI gain is not a held-out biological-quality discovery.

### The selected quality change fails the substantial-improvement criterion

Outer macro-F1 is **0.90268 ± 0.00396** for the baseline and **0.90415 ± 0.01816** for H4, where ± is seed SD. Paired F1 changes are +0.01610, +0.00128 and −0.01299, averaging **+0.00147**. The predeclared acceptance threshold was +0.02. Accuracy falls from 0.93953 to 0.93580; ARI rises from 0.65556 to 0.67048. The result is mixed and insufficient to change defaults.

Cross-batch edge-weight fraction falls from 0.62434 to 0.26137 under H4. Even an improvement in BM1 label transfer would not prove better cross-donor integration. There is only one annotated sample, and seed variation is not donor variation. Per-class effects also conflict; for example, NK worsens in all three outer seeds. [Per-class evidence](../results/validate-per-type.csv)

![Screening and held-out quality comparison](../results/quality-comparison.png)

### H5 gives a verified sparse-kernel speedup

Fixed-seed sparse synthetic neighborhoods isolate the denominator calculation. Each size checks complete overlap-coefficient equality at tolerance 1e−14, then measures five timings per method and cumulative R allocations.

| Cells per side | Dense median seconds | Sparse median seconds | Speedup | Dense → sparse allocation, MiB |
|---|---:|---:|---:|---:|
| 1,000 | 0.084 | 0.026 | 3.2× | 81.2 → 12.8 |
| 3,000 | 0.946 | 0.096 | 9.9× | 658.9 → 40.9 |
| 6,000 | 2.941 | 0.186 | **15.8×** | **2,555.6 → 83.5** |

The largest individual allocation at 6k drops from 274.7 to 13.4 MiB. Cumulative allocation is not peak RSS. Full graph timings around 15–17 seconds include other operations and do not supply a controlled old/new end-to-end speed comparison. [Measured kernel results](../results/snn-performance.csv)

## 6. Relation to modern integration approaches

The following methods were researched, **not run on the current panel**. They are relevant contemporary alternatives, not a universal ranking or proof that the fork reaches state of the art. Evaluation should jointly assess rare populations, coarse cell identity, within-type continuous structure, and batch effects.

| Method / primary source | What it contributes | Implication for Conos |
|---|---|---|
| [scCRAFT, 2025](https://www.nature.com/articles/s42003-025-07988-y) | Generative representation learning, batch removal and within-batch topology protection | Local-neighborhood preservation is a substantive target; stronger mixing alone is insufficient |
| [scPoli, 2023](https://www.nature.com/articles/s41592-023-02035-2) | Conditional generative sample representations and cell-type prototypes | A useful comparator for multi-donor annotation and population analysis |
| [scIB-E, 2025](https://link.springer.com/article/10.1186/s13059-025-03869-z) | Evaluation of biological structure within cell types | Coarse-label ARI/F1 can miss erased maturation gradients |
| [scDecorr, 2026](https://www.nature.com/articles/s41598-026-50586-z) | Self-supervised representations using paired distortions and decorrelation | Tests whether initial linear pairwise matches limit integration quality |
| [Semi-supervised benchmark, 2026](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1014008) | Studies annotation imperfections across integration methods | Label supervision needs robustness tests; imperfect anchors can mislead |

A sensible next experiment uses a processed multi-donor reference with annotations in every batch and some populations deliberately absent. Compare default Conos with a nonlinear representation feeding the same graph pipeline, and separately with locally adaptive correspondence weights. Keep an expression-only within-type structure endpoint and independent donor evaluation. These are future hypotheses, not validated changes from this pilot.

The RNA-velocity experiments in the companion report address dynamics using a different processed mouse dataset. They do not measure an improvement to Conos integration, and their fate scores must not be mixed with ConosPanel label-transfer scores.

## 7. Commands and practical use

The following compact example illustrates the package API. `panel` is the named author count-matrix list, and `known.labels` must be a named reference-label vector supplied by the user or annotation source; evaluation labels must be withheld.

```r
library(conos)
library(conosPanel)
set.seed(20261203)
p2 <- lapply(panel, function(cm) pagoda2::basicP2proc(
  cm, n.cores=1, min.cells.per.gene=0, n.odgenes=2000,
  nPcs=40, get.largevis=FALSE, get.tsne=FALSE, make.geneknn=FALSE))
con <- Conos$new(p2, n.cores=1)
con$buildGraph(k=15, k.self=10, k.self.weight=0.1,
  space="PCA", ncomps=40, n.odgenes=2000,
  matching.method="mNN", metric="angular")
con$findCommunities(name="leiden")
groups <- con$clusters$leiden$groups
con$embedGraph(method="UMAP")
con$plotGraph(groups=groups)
pred <- con$propagateLabels(known.labels, method="diffusion")
pred$labels
pred$uncertainty
raw <- con$getJointCountMatrix(raw=TRUE)
pseudobulk <- con$getClusterCountMatrices(groups=groups)
```

Create a **fresh Conos object** when changing gene counts, component counts or scaling settings. The projection cache is keyed by reduction-space/sample-pair identity rather than a complete parameter fingerprint; reusing one object can inadvertently reuse old projections. Rebuild downstream communities and layouts after changing the graph.

From the repository root, exact analysis scripts are:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/mnt/tank/opt/R/4.4.2/bin/Rscript benchmarks/install.R
/mnt/tank/opt/R/4.4.2/bin/Rscript benchmarks/check.R
/mnt/tank/opt/R/4.4.2/bin/Rscript benchmarks/smoke.R
/mnt/tank/opt/R/4.4.2/bin/Rscript benchmarks/prepare.R
/mnt/tank/opt/R/4.4.2/bin/Rscript benchmarks/evaluate.R screen
/mnt/tank/opt/R/4.4.2/bin/Rscript benchmarks/evaluate.R validate
/mnt/tank/opt/R/4.4.2/bin/Rscript benchmarks/snn-performance.R
/mnt/tank/opt/R/4.4.2/bin/Rscript benchmarks/demo.R
python benchmarks/plot-demo.py
```

The private library is reached through `.Rlib`; downloaded matrices, package installations, compiled outputs and large cached objects remain outside Git. See [detailed algorithms](../ALGORITHMS.md), [original benchmark report](../REPORT.md), [frozen hypotheses](../HYPOTHESES.md), [screening results](../results/screen-metrics.csv), and [held-out results](../results/validate-metrics.csv).

Keep the tested compatibility fixes and equivalent sparse calculation. Preserve default integration settings until an independently annotated multi-donor benchmark demonstrates a meaningful biological-quality gain.
