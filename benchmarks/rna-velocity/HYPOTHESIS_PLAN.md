# Four follow-up hypotheses, before new test scores

Date: 2026-12-04. Reuse prepared LARRY matrices and the frozen outer clone split.
Retain the previous 115 inner-training / 39 validation clone split. No raw read
processing, no new large downloads, no subagents. An existing test set is being
reused; this is exploratory development, not independent replication. Positive
results mean an observed improvement against a specified control, not a license
to tune against test labels or discard negative experiments.

## H1: regulatory programs and compartments

The literature distinguishes nuclear unspliced, nuclear spliced and cytoplasmic
spliced RNA. LARRY has no measured compartment assignment, so spatial validation
is NOT_ELIGIBLE. Discuss a three-compartment kinetic model without pretending to
fit hidden compartments. Test a narrower computable proxy: literature-defined
myeloid regulatory and maturation gene programs as a compact state representation.
Compare logistic classifiers from spliced program scores versus paired spliced /
unspliced program scores. Select regularization {0.1,1,10} by validation-clone
Brier. Gene sets are defined before scoring and never selected from test labels.
These are regulatory-program proxies, not inferred intracellular signaling graphs
or protein activities. Original prepared full-gene counts supply missing markers.

## H2: scITD-inspired pseudobulk tensor completion

scITD normally factorizes donor x cell type x gene pseudobulk tensors. These data
do not provide that donor design. Instead build clone x culture day x PC tensors,
using the fixed eight-PC representation fitted on training cells. Fit a low-rank
Tucker-style model to training-clone mean states at days 2/4/6; infer a new clone's
latent factors from its day-2 fiber only. Tune clone rank {2,4,8}, time rank {2,3}
and latent ridge {0.1,1,10} using validation future-centroid MSE. Compare future
distributions and centroids with the old finite-width flow and static conditional
Gaussian. Prediction covariance combines training residual between-clone
variation and observed within-clone variation. Also evaluate a full-rank ridge
conditional predictor as a simpler matched-information control. This adaptation
is not an execution of scITD and does not create observed intermediate data.

## H3: allowed-state panel with conservative RNA constraints

Use empirical training-clone future states as the support panel. Query weights
depend on distance to each training clone's day-2 mean state. Tune kernel width
{0.25,0.5,1,2} times median fifth-neighbor distance. This preserves within-clone
future distributions and a latent link between days. Compare no-RNA weights with
RNA as a soft veto: exp(-lambda max(0,-cos(v,delta))^2), lambda {1,4,8}.
Reverse-RNA control uses the selected positive-RNA parameters without retuning.
Tune by validation clone Brier; evaluate held-out Brier/AUROC and day-4/day-6
energy score. Endpoint panels are a discrete conditional forecast, not proof of
a continuous physical trajectory. Do not equate transcriptomic support with all
biologically reachable states.

## H4: differential velocity as a state-adjusted clonal association

Conventional scVelo differential kinetics and VeloCycle already address related
questions. No replicated treatment/donor design exists here. Test only whether
day-2 velocity differs between eventual fate cohorts after adjustment for eight
expression PCs, log RNA depths and starting population. Select 20 genes by
absolute adjusted training-clone coefficient. Freeze their identities and test
held-out coefficients with 2,000 clone-label permutations within coarse expression
strata, controlling BH FDR over the 20 selected genes. Report effect signs and
replication; no cell-level pseudo-replicate p-values or causal condition claims.
Linear adjustment and transductive smoothing remain limitations.

## Evaluation and claim boundary

All predictive models are trained without outer-test fate labels. Fit PCA and
program scaling on the relevant training set; reuse of prior HVGs/velocity moments
keeps this a transductive benchmark. Evaluate the same 103 eligible test clones.
Use paired clone bootstrap intervals, and distinguish fate from full-state
forecast quality. Report every family and frozen validation selection. The
prepared release excludes genuinely bifating clones. Keep negative outcomes.
The existing Conos experiments are summarized separately; do not relabel tuning
ARI improvements as independently validated integration-quality gains.
