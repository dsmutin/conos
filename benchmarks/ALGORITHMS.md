# Conos: commands, implementation, and research context

This guide describes this checkout's implementation and literature available on 2026-12-03. Experiment definitions and acceptance criteria are in [HYPOTHESES.md](HYPOTHESES.md); no biological improvement is established by this guide.

## What the package does

Conos integrates single-cell RNA-seq samples by building a weighted graph whose vertices are cells and whose edges represent plausible within- and between-sample relationships. Communities identify recurrent populations; graph diffusion transfers annotations; an embedding displays the graph. The original paper describes integration through multiple plausible sample mappings, rather than one globally corrected expression matrix. [Barkas et al., Nature Methods, 2019](https://www.nature.com/articles/s41592-019-0466-z)

Graph integration does **not** make all expression values batch corrected. Pagoda2 preprocessing, raw counts, graph weights, and two-dimensional coordinates are different objects. A compact UMAP is not evidence that biological differences have been preserved. Conditions, donors, and technologies can be confounded; maximizing batch mixing alone can erase genuine populations.

## Minimal commands

The named `conosPanel::panel` list contains sparse genes-by-cells count matrices. Retain unique cell IDs across samples. These are illustrative API commands; the scripts in this directory record the actual benchmark settings and results.

```r
library(conos)
library(conosPanel)
set.seed(20261203)

# Preprocess each sample independently; do not calculate sample embeddings.
p2 <- lapply(panel, function(cm) pagoda2::basicP2proc(
  cm, n.cores=1, min.cells.per.gene=0, n.odgenes=2000,
  nPcs=40, get.largevis=FALSE, get.tsne=FALSE, make.geneknn=FALSE))

newConos <- function() Conos$new(p2, n.cores=1)
con <- newConos()
con$buildGraph(k=15, k.self=10, k.self.weight=0.1,
  space="PCA", ncomps=40, n.odgenes=2000,
  matching.method="mNN", metric="angular")
con$findCommunities(name="leiden") # default: leidenAlg::leiden.community
groups <- con$clusters$leiden$groups
con$embedGraph(method="UMAP")
con$plotGraph(groups=groups)

# Known labels: named character/factor vector, names equal to cell IDs.
# Use only the reference/training portion, never the evaluation labels.
pred <- con$propagateLabels(known.labels, method="diffusion")
pred$labels
pred$uncertainty
pred$label.distribution

# Descriptive cluster markers; these are not a replicated condition test.
markers <- con$getDifferentialGenes(groups=groups)
raw <- con$getJointCountMatrix(raw=TRUE)
pseudobulk <- con$getClusterCountMatrices(groups=groups)
```

`known.labels` must be supplied from an annotation source. For the demo, the author's `inst/extdata/cellannot.txt` labels cover BM1 only. `getClusterCountMatrices()` sums raw counts per cluster within each sample. For replicated condition comparisons, `conos::getPerCellTypeDE(con, groups=groups, sample.groups=condition.samples, ref.level="control")` aggregates raw counts and calls DESeq2; `condition.samples` must be a named list of two vectors of actual sample names, including `control`. Biological replicates and a defensible design remain essential. The four demo samples do not establish a general condition-effect study.

## What happens behind the commands

| Stage | Actual implementation and consequences |
|---|---|
| Preprocessing | Pagoda2 normalizes counts and identifies overdispersed genes and sample PCs. Conos accesses the resulting expression through adapters, also supporting Seurat objects. Preserve raw counts for count-based inference. |
| Pairwise genes and PCA | `commonOverdispersedGenes()` selects genes for a sample pair. `quickPlainPCA()` scales the pair's expression, calculates separate gene-loading matrices with truncated SVD (`irlba`), concatenates/interleaves the sample loading columns, and returns them as `CPC`. This is a concatenated pair-specific projection basis, not one pooled PCA, nor a learned nonlinear latent model. |
| Projection and centering | `getPcaBasedNeighborMatrix()` projects both samples onto that basis, using a common cell-count-weighted mean by default. `common.centering=FALSE` uses each sample's own mean. The latter can remove residual shifts but also real composition differences. Variance scaling emphasizes variation shared by samples. |
| Between-sample neighbors | `getNeighborMatrix()` calls approximate neighbor search through `N2R::crossKnn()` in both directions. `mNN` retains reciprocal links and takes the geometric mean of directional similarities. `NN` takes their union with averaged weights, allowing more one-sided links. Larger `k1` expands candidate matches before pruning towards `k`; this increases alignment strength and can create incorrect matches when populations are absent. |
| Edge weights | Angular distances become `max(0, cor.base - distance)`, with `cor.base=1` under default alignment strength. L2 distances become `exp(-distance/l2.sigma)`. Small similarities are dropped. Thus neighbor membership and edge strength both matter. |
| Local structure | Within-sample neighbors are added with multiplier `k.self.weight` (default 0.1). Increasing it protects local structure but can preserve technical separation. Optional SNN reweights existing links by neighborhood agreement. Its historical overlap is intersection divided by the smaller neighborhood size, **not** intersection divided by union. Quantile stretching changes the weight range; avoid calling it a different overlap statistic. |
| Communities | `findCommunities()` defaults to Leiden, grouping the weighted graph rather than clustering an expression matrix or UMAP coordinates. Resolution and objective influence granularity; rare populations require separate checks. The benchmark uses its explicitly specified clustering implementation for comparable arms. |
| Display | `embedGraph()` uses graph-based largeVis by default, or UMAP when requested. `plotGraph()` colors stored coordinates. Layout changes can improve readability without improving integration. |
| Labels | `propagateLabelsDiffusion()` invokes C++ weighted diffusion, with fixed initial labels by default and fading/convergence parameters. `propagateLabels()` selects the maximum label weight and returns uncertainty as `1 - max(label.distribution)`. This is a graph-derived confidence score, not a calibrated probability of correctness; inspect disconnected cells and out-of-reference populations. |
| Differential expression | `getDifferentialGenes()` combines per-sample Pagoda2 marker evidence and optional specificity/AUC statistics. `getPerCellTypeDE()` instead collapses raw counts by cell type and sample, then compares sample groups with DESeq2. Both depend on valid cell grouping and experimental design. |

Source entry points: [R/conclass.R](../R/conclass.R), [R/conos.R](../R/conos.R), [R/de_functions.R](../R/de_functions.R), and [sccore label propagation](https://github.com/kharchenkolab/sccore).

### Cache pitfalls

`private$updatePairs()` caches by reduction-space name and sample-pair name, not a complete fingerprint of gene counts, component counts, expression, or scaling settings. Repeating `buildGraph(n.odgenes=..., ncomps=...)` on the same object can reuse an earlier projection. Use `con <- newConos()` for every changed gene/PC/scaling setting and then rebuild graph, communities, and embedding. Changing samples also does not automatically update derived results. Save preprocessing separately and record all graph settings and seeds. All-pairs integration scales with the number of sample pairs; `matching.mask` can reduce comparisons, but changes the available biological evidence.

## Modern comparison and improvement directions

These are research comparisons and motivations for the existing five experiments, not additional empirical hypotheses or claims that the following models were run here. There is no universal winner across tissues, batch compositions, label quality, compute budgets, and endpoints.

| Primary source | Relevant method/evidence and implication for Conos |
|---|---|
| [scCRAFT, Communications Biology, 2025](https://www.nature.com/articles/s42003-025-07988-y) | Combines a variational autoencoder, adversarial batch removal, and a dual-resolution within-batch triplet objective. The topology term counters overcorrection under heterogeneous composition. For Conos, this motivates evaluating local topology protection and neighborhood agreement (H4/H1), rather than rewarding mixing alone. This is an analogy; changing edge weights does not implement scCRAFT. |
| [Semi-supervised benchmark, PLOS Computational Biology, 2026](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1014008) | Tests six datasets under realistic annotation imperfections. Label supervision often loses its advantage; scANVI and ssSTACAS show modest robustness, while scCRAFT is a strong unsupervised comparator in that study. For Conos, reference labels should be withheld from graph selection/evaluation as specified in the experiment protocol, and noisy labels should not be treated as infallible anchors. These results do not rank Conos on the current demo. |
| [scPoli, Nature Methods, 2023](https://www.nature.com/articles/s41592-023-02035-2) | Uses a conditional generative model and cell-type prototypes for semi-supervised integration and annotation. Its learned sample representations address population-level comparisons beyond a cell graph. This is a useful external comparator when trusted annotations and multiple donors exist. Conos diffusion has different supervision and uncertainty semantics; prototype machinery would be a larger method change, outside these five tests. |
| [scIB-E, Genome Biology, 2025](https://link.springer.com/article/10.1186/s13059-025-03869-z) | Extends evaluation to biological structure within cell types and studies correlation-based preservation losses. Good coarse cell-type separation can hide lost continuous states. Accordingly, a Conos improvement should ultimately preserve within-type neighborhoods, marker programs, and donor-associated signals, alongside rare-type accuracy and batch correction. The current demo evaluation does not establish all of these endpoints. |
| [scDecorr, Scientific Reports, 2026](https://www.nature.com/articles/s41598-026-50586-z) | Uses distorted expression views, a shared Siamese encoder, domain-specific batch normalization, and feature decorrelation without cell-type labels or explicit cross-domain matching loss. It offers an alternative to reliance on initial cross-sample neighbors. A nonlinear representation comparator could test whether pairwise linear projections limit quality, but it is not implemented or evaluated in this five-hypothesis pilot. |

The immediate Conos changes are intentionally narrower: SNN weighting/quantiles (H1), sample centering (H2), consensus gene ranking (H3), local edge strength (H4), and an equivalent sparse SNN kernel (H5). Prioritize held-out macro-F1 and rare classes over prettier plots or greater mixing. A kernel speedup requires equal outputs; quality gains require independent donor replication before broader claims. The current BM1-only labels support a transductive pilot, not a full integration benchmark or a claim of state-of-the-art performance.
