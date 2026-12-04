# Segment-specific differential velocity, before held-out results

Date: 2026-12-04. User approved examining differential velocity by segments.
Use the existing eligible-source 152 training / 103 test clone cohort. The outer
test set has already been used; this extension is exploratory, not replication.

## Primary segments: observed culture days

Compare days 2, 4 and 6 separately. Day 2 retains undifferentiated source cells;
later days retain observed descendants. Average velocity and covariates within
clone/segment; never treat individual cells as independent replicates.
Use the original 441 velocity genes. Within each segment adjust eight training-PCA
expression scores, log spliced/unspliced depths and starting-population fraction.
Select 20 genes per segment by absolute adjusted training coefficient, freeze
identities, then estimate held-out effects. Repeating a clone across days does
not supply independent biological replicates.

## Secondary segments: expression neighborhoods

Fit four KMeans segments to outer-training eight-PC cell states, with equal-clone
weights and fixed seed 20261204. Assign test cells to the frozen centers. Do not
choose segment count by test associations. For each segment, aggregate per clone;
adjust expression PCs, RNA depths, starting population and mean culture day.
Select up to 20 genes per eligible segment on training coefficients only.
This partitions expression states, not measured anatomical compartments.

## Identifiability and eligibility

Require at least 15 training and 8 test clones in each fate cohort in a segment,
and at least five residual degrees of freedom after controls and fate. Also fit
an expression-only propensity model using training clones; report test overlap
fraction (propensity in [0.1,0.9]). If fewer than 50% of test clones have overlap,
mark the segment INSUFFICIENT_OVERLAP and do not claim a conditional fate effect.
No lowering thresholds to obtain a positive result.

## Tests and interpretation

Use a studentized residualized cohort coefficient. Permute entire clone labels
2,000 times within four coarse baseline day-2 expression strata, preserving a
clone's permuted label across all its segments. Apply BH across all eligible
segment-gene tests (not separately per winning segment), and report permutation
max-|t| family-wise p-values as a stronger descriptive control. Covariates and
segment assignment remain fixed. Export nominal findings, sign replication and
all missing-data statuses. Compare day-2 results with the earlier global test;
changed studentization/strata are a separate analysis, not retroactive correction.

This data design compares eventual fate cohorts, not randomized conditions.
Linear adjustment, coarse-stratum exchangeability and transductive smoothing
remain limitations even when a permutation result is small. A segment effect
is an association in this preparation, not a causal kinetic-rate change.
