# Conos fork development

This checkout adapts `/start-dev` to the existing GPL-3 R/C++ package. Native R APIs and tests remain authoritative; no unrelated Python package scaffold is introduced.

- [Contracts](Contracts.md)
- [Testing](Testing.md)
- [Experiments and reproduction](../benchmarks/README.md)
- [Algorithm and literature guide](../benchmarks/ALGORITHMS.md)

Call graph: `pagoda2::basicP2proc()` → `Conos$new()` → pair-specific variable genes / PCA → N2R reciprocal neighbors → joint weighted graph → communities, graph embedding or label diffusion. Differential expression uses raw counts at the appropriate sample/cluster grain.
