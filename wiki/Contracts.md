# Development contracts

| Boundary | Contract | Evidence |
|---|---|---|
| Input | Named list of Pagoda2 or Seurat samples; unique cell IDs across samples | Tutorial panel and test fixtures |
| Seurat v5 | Join matching split layers on a local assay copy; preserve cell order; reject layers missing object cells | Native compatibility tests |
| Graph | Weighted undirected joint graph; gene/PC/scaling experiments use fresh Conos objects | Full-panel benchmark |
| SNN | Preserve historical overlap coefficient; quantile mapping reaches [0,1] and handles degenerate input | Exact equivalence and endpoint tests |
| Embedding | Matrix with cells as row names; accepts a normal matrix/array class vector | Native compatibility tests |
| Quality | Screen on tuning labels; evaluate selected arm on reserved labels; no donor-generalization claim | HYPOTHESES.md and metric CSVs |
| Publishing | Commit/push only to a separate dev branch of dsmutin/conos | Explicit user authorization |

`DESCRIPTION` retains the upstream version convention. No public method signature is added for the experimental rank-based gene selector.
