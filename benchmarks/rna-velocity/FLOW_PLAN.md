# Gradual branching flow: pre-result comparison plan

Use the existing 2,315 real LARRY cells, paired RNA layers, clone IDs and frozen
outer 60/40 clone split. No new data downloads or read processing. Two CPU wall
clock hours remain the limit. The previous 103 outer test clones remain untouched
for model selection. Previous test results are already public, so this is a
prospective extension on a reused benchmark, not a fresh independent replication.

Fit time-dependent Gaussian tubes for the two fate-selected cohorts at days
2/4/6, with a moving center and a full covariance (branch width). Interpolate
means and positive-definite covariance matrices between observations. Use a
mixture of locally mean-reverting Ornstein–Uhlenbeck flows, with soft assignment
and diffusion throughout state space; no designated branching point or initial
hard fate assignment. Simulated particles can separate gradually into two clouds.
Widths are in standardized expression-PC units, not micrometers. This is a
diffusion model inspired by comparative trait evolution, not a phylogenetic
speciation likelihood and not an implementation of PRESCIENT.

At component b, use drift mu'_b + (0.5 Sigma'_b Sigma_b^-1 - kappa I)(z-mu_b)
and diffusion covariance per unit time 2 kappa Sigma_b. Mix drift and diffusion
using instantaneous Gaussian density responsibilities. Without RNA correction,
the corresponding Fokker–Planck equation has the interpolated mixture as a
solution. The isotropic ablation replaces each covariance by trace(Sigma)/d I.
Use modest shrinkage (25% toward diagonal, plus 0.1 I) to avoid near-singular fits.
Weight each clone equally within cohort/day when fitting moments.

Project existing stochastic RNA velocities into log-expression PCs with the
Jacobian v/(1+Ms). Learn a smooth RBF velocity field on training cells only.
Fit a nonnegative scalar conversion to projected training-clone mean changes per
day. Compare tube drift against blends with this RNA field (weights 0.25/0.5).
Also evaluate reversed RNA with the positive-RNA selected parameters, without
retuning on test data. Velocity moments/HVGs originate in the prior transductive
checkpoint, so neither the old nor new benchmark is strictly inductive.

Within the old outer-training clones, make a fixed stratified 75/25 inner split.
Tune by inner-validation clone Brier score only: PC dimension {3,8}, relaxation
kappa {0.05,0.2}/day, isotropic/full width, RNA blend {0,0.25,0.5}. Each family
selects its parameters independently within this grid. Use 64 particles/cell and
0.25-day Euler steps for selection; 256 particles/cell and 0.125-day steps for
the frozen outer test. Use common random numbers within comparisons.

Controls: frozen previous Markov predictions; Gaussian day-2 fate classifier;
logistic day-2 expression classifier tuned on the same inner split. The new
tubes use training fate identities, times and clone information, more supervision
than the old Markov model. Attribute any RNA benefit only to the matched no-RNA
flow comparison. Compare AUROC, Brier and log loss on clone-averaged day-2
predictions against observed day-6 fate; paired clone bootstrap confidence
intervals, no cell-level pseudo-replicate testing.

Also evaluate predicted day-4/day-6 clone expression distributions using energy
score and clone-centroid squared error. Compare with persistence and a static
Gaussian conditional forecast using the same fitted tubes. This tests future
state quality beyond terminal classification. Report the exact subset with
observed future cells. Day 2 is the forecast start; culture day supplies the time
axis, it is not inferred from U/S.

Save tube widths/overlap, validation grid, frozen choices, per-clone outcomes,
simulation figures, versions and numerical diagnostics. Check covariance
positive definiteness and analytic drift/covariance identities. Check numerical
sensitivity to step size and simulation seed for the chosen flow. Do not select
the outer-test winner and claim its score is an unbiased final estimate.
Selected pure clones still cannot establish a true bifating biological region,
cell division/death rates, calibrated population fate probabilities, or causality.
