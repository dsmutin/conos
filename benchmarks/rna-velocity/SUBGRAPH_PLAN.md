# H5: bootstrap-stable differential-velocity subgraphs

Date: 2026-12-04. Separate user-requested hypothesis, inspired by MetaFX's
extraction of group-relevant connected graph features. Reference:
https://github.com/ctlab/metafx and DOI 10.1093/bioinformatics/btag018.
This adaptation uses a gene-expression coexpression graph, not a de Bruijn graph,
and is not an execution or reproduction of MetaFX.

## Fixed design

Use the same eligible-source 152 training / 103 held-out test clones, 441 previously
fitted velocity genes and the already fixed segment definitions. Only segments
meeting SEGMENT_PLAN.md coverage/overlap gates enter testing. No result-based
threshold relaxation. This retains day-2 progenitors and expression segment 2.
The current graph is a graph of genes, not an anatomical or physical cell graph.

Within each segment, aggregate per clone. Regress velocity on the eight expression
PCs, RNA depths, starting population and (for expression segments) mean day.
Divide residuals by training residual SD gene-by-gene. Apply the training
regression/scales to test clones for module scoring; refit nuisance adjustment
within test clones when testing associations. Negative velocities are retained:
they are derivatives, not read counts or nonnegative molecular abundances.

Build training-only positive gene coexpression edges from normalized spliced
clone means: correlation >= 0.30 and membership in either endpoint's five nearest
positive-correlation neighbors. Keep the graph fixed during clone bootstraps;
the stability estimate is conditional on this graph. Gene graph stability itself
is not established by this procedure.

For 300 stratified training-clone bootstraps, refit nuisance adjustment and obtain
studentized cohort effects. Retain genes with at least 90% bootstrap sign agreement
and an 80% percentile coefficient interval excluding zero. Within each sign,
extract connected components of the induced graph. Components with 3-60 genes
are candidate modules. Do not select one attractive component on test results;
freeze and evaluate every eligible module.

## Held-out endpoints and controls

Module score is the equal-gene mean of standardized residual velocity, oriented
by its training effect sign. Primary outcome is its state-adjusted cohort effect
in held-out clones. Test with 2,000 whole-clone label permutations within the
fixed baseline-expression strata, sharing each permutation across segments.
Report BH across all modules and permutation max-|t| family-wise p-values.
Report paired training sign replication and 2,000 stratified held-out clone-bootstrap
intervals for each effect. Frozen modules are also evaluated using spliced
expression alone, distinguishing velocity-module association from state abundance.
This is a velocity-activity contrast; literal cell abundance is a different target.

Absence of eligible connected modules is NOT_ELIGIBLE, not a biological null.
A stable training module without held-out evidence is not a discovered
velocity-differential program. Even a replicated association is noncausal in this
pure-fate preparation and remains subject to state-adjustment/smoothing limitations.
No gene/pathway enrichment is used to tune discovery or rescue negative results.

## Secondary normalization diagnostic (added after primary signed results)

The 16 primary signed-activity modules were inspected before this amendment; none
passed multiplicity correction. To address the requested abundance wording more
literally, keep these frozen modules and also measure each module's share of
positive, direction-oriented standardized residual-velocity mass. This is an
explicitly post-primary exploratory diagnostic, not a pre-registered discovery.
Normalize with the training nuisance fit and gene SD, retain negative direction
by orienting each module, and divide by the total positive mass over all 441 genes.
Evaluate both signed activity and mass share under one 32-test BH/max-|t| family.
Do not change module composition, graph thresholds or segments. The share is a
compositional kinetic-model quantity, not molecule counts or cell abundance.

## Post-selection topology robustness diagnostic

After activity testing, resample training clones 300 times and rebuild correlation
edges using the original threshold/top-five rule. Measure complete connectivity
of each already frozen gene module. Do not select or drop modules using this
post-selection diagnostic. It distinguishes stable gene-effect signs from stable
graph structure. No frozen module achieves 80% connectivity recovery (range
0–54.7%); robust graph structure is therefore not established.
