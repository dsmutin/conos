# Conos development experiments

Defined before inspecting results. Source: fork commit e656464d7063550340647f11230ce066cddf3868, conosPanel 1.0.0.

## Data and evaluation contract

The four 3,000-cell matrices are HCA bone marrow/cord blood samples, the tutorial subset of the paper's sample collection. The 3,000 author labels cover BM1 only and include 13 classes, including "dying cells". These annotations are reference labels, not independently verified ground truth.

All arms see exactly the same preprocessed expression. No reference labels enter graph construction. Reserve 30% of each labeled class using seed 20261203. Screen on the remaining labels with seeds 11, 22, 33: 20% of this tuning subset labels the graph, and the remaining tuning cells are queries. Choose the highest mean macro-F1 alternative; compare it with baseline on the reserved cells using seeds 44, 55, 66. Expression of query cells is visible, which is valid transductive evaluation. This is not a test of a model on unseen donors.

Primary endpoint: unweighted mean F1 over all reference classes (missing predictions count as errors). Secondary endpoints: accuracy, coverage, ARI with fixed-resolution Louvain clustering, annotated edge purity, graph connectivity, per-class F1. Cross-sample edge weight is only a diagnostic; BM/CB differences can be biological. Do not select by UMAP or by mixing alone. Do not claim SOTA from this one-donor evaluation.

A candidate is a substantial *pilot* quality improvement if held-out macro-F1 rises at least 0.02 absolute, with no ARI loss above 0.03. Replication across independent annotated donors is still required. Timings are wall clock with one BLAS/OpenMP thread and one Conos worker. Equal outputs and a kernel speedup of at least 3x count as a useful performance result, but never as an end-to-end speed claim.

## Five hypotheses

| ID | Change | Control and check |
|---|---|---|
| H1 | Shared-neighbor weighting suppresses spurious cross-sample links; the documented quantile stretch restores its useful weight range. | Compare no SNN, legacy SNN (with only the R vector-condition fix), and corrected SNN. Preserve historical overlap-coefficient semantics; do not silently substitute true Jaccard. |
| H2 | Centering each sample separately reduces residual sample shifts. | `common.centering=FALSE` versus the default TRUE. This could also remove genuine biology. |
| H3 | Rank-aware consensus HVGs resolve alphabetical ties more meaningfully. | Order first by the original frequency across sample HVG lists, then mean rank (missing genes rank after the list), then gene name. Exactly 2,000 genes as in baseline. Experimental namespace override only; keep it out of the public API unless validated. |
| H4 | Stronger within-sample edges preserve local biological neighborhoods. | `k.self.weight=1` versus 0.1. Check rare-type F1 and batch connectivity as well as mean quality. |
| H5 | Avoiding the dense SNN denominator gives a major speed/memory improvement with identical overlaps. | Dense historical formula versus sparse index-based denominator on fixed-seed synthetic sparse neighborhoods at 1k/3k/6k cells. Compare coefficients to tolerance 1e-14 and record allocation totals, largest allocation, and median of five timings. Synthetic data only tests this kernel, not biological quality. |

## Reproduction order

Run `install.R`, `smoke.R`, `prepare.R`, `evaluate.R screen`, `evaluate.R validate`, and `snn-performance.R` from the repository root. See README.md in this directory for environment variables and complete shell commands.
