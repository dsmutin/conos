# Gradual branching with finite-width stochastic flows

The continuous flow with full branch covariance improves held-out fate probability
error in this benchmark. Adding the existing RNA velocity field does not help.
The same flow is less accurate for future expression distributions than a simpler
conditional Gaussian forecast, so this is not yet a validated full cell world model.

## Model and its evolutionary analogy

Instead of assigning one branching point, fit two overlapping probability tubes
in expression space. Each tube has a time-dependent center and covariance;
its width and orientation change as the distributions separate. At each simulated
state, soft density responsibilities determine a mixture of directed drift and
anisotropic noise. Particles can change their branch affinity during simulation;
no hard fate is assigned at initialization.

This borrows the moving-optimum and stochastic trait-spread ideas of multivariate
Ornstein–Uhlenbeck models used in comparative evolution
([Butler and King](https://doi.org/10.1086/426002)). Related cellular frameworks
include [PRESCIENT](https://doi.org/10.1038/s41467-021-23518-w) and the 2026 study
[Trajectory inference for a branching SDE model of cell differentiation via lineage tracing](https://doi.org/10.1007/s00285-026-02375-5).
The code here is a small custom model, not an implementation or benchmark run of
those packages. It does not infer a speciation tree, division rate or extinction
rate. The two terminal identities are supplied from training cohorts.

For branch b with mean mu_b(t) and covariance Sigma_b(t), use

\[
b_b(z,t)=\dot\mu_b+
 [\tfrac12\dot\Sigma_b\Sigma_b^{-1}-\kappa I](z-\mu_b),
\qquad a_b(t)=2\kappa\Sigma_b(t).
\]

Instantaneous Gaussian responsibilities r_b(z,t) give

\[
dZ_t=\sum_b r_b b_b\,dt+
 \operatorname{chol}(\sum_b r_b a_b)\,dW_t.
\]

Without RNA correction, the corresponding Fokker–Planck equation admits the
interpolated Gaussian mixture as a marginal solution. Means and SPD covariances
interpolate between culture days 2/4/6. A 25% diagonal shrinkage plus 0.1 I
stabilizes covariance estimation. Equal clone weights within cohort/day prevent
large captured clones dominating fitted widths.

Width is measured in standardized expression-PC units. It combines biological
heterogeneity, measurement noise and possible capture effects; it is not a
micrometer-scale anatomical measurement. Population mass is conserved in the
simulation. There is no fitted cell birth/death process.

![Simulated particles](flow-results/gradual-branching.gif)

## Evaluation design

Same prepared 2,315 real LARRY cells, frozen outer 154-training/104-test clone
split; 103 test clones have eligible day-2 undifferentiated source cells. A fixed
inner split of 115 training and 39 validation clones selects parameters by Brier
score. The pre-result [FLOW_PLAN.md](FLOW_PLAN.md) specifies all 24 flow candidates:
3/8 PCs, kappa 0.05/0.2 per day, spherical/full covariance, RNA blend 0/0.25/0.5.
Final predictions use 256 particles per source cell and 0.125-day Euler steps.

All flow families selected eight PCs and kappa=0.2/day; the positive-RNA family
selected blend 0.5. Choices were saved before outer-test scoring. The RNA field
projects v/(1+Ms) into log-expression PCs and learns a 24-center RBF field from
training cells, with a nonnegative scale fitted to training clone mean changes.
A reversed-RNA control uses the same parameters without retuning.

New flow models use training times and clonal fate identities, unlike the old
Markov kernel. Consequently, the comparison to old Markov scores is a comparison
of modeling pipelines with different supervision. Spherical/full-width flows use
matched supervision and tuning. Day-2 Gaussian and logistic classifiers control
for access to training-clone fate labels in the same latent representation.

The previous transductive velocity/HVG checkpoint is retained; PCA for each new
fit uses only its training cells. Future expression in the prior velocity
smoothing means this remains a transductive benchmark. The outer test set has
also been used in the previous MVP. Results are exploratory extensions, not a
new independent replication or donor-level validation.

## Held-out terminal fate quality

Predictions and outcomes are averaged by clone. Lower Brier and log loss are better.

| Model | AUROC | Brier | Log loss | Accuracy at 0.5 |
|---|---:|---:|---:|---:|
| Previous expression Markov | 0.785 | 0.235 | 0.662 | 0.670 |
| Previous velocity Markov | 0.752 | 0.319 | 0.862 | 0.524 |
| Spherical-width flow | 0.774 | 0.202 | 0.591 | 0.660 |
| **Full-width flow, no RNA** | **0.834** | **0.168** | **0.503** | 0.738 |
| Full-width flow + RNA | 0.835 | 0.178 | 0.534 | 0.699 |
| Full-width flow + reversed RNA | 0.837 | 0.174 | 0.526 | 0.786 |
| Day-2 Gaussian fate classifier | 0.762 | 0.197 | 0.573 | 0.680 |
| Day-2 logistic fate classifier | 0.765 | 0.195 | 0.573 | 0.709 |

The full-width flow reduces Brier error by **28.6%** relative to the old
expression Markov model, and **16.9%** relative to the spherical flow. Paired
bootstrap over 103 clones gives:

| Comparison | Delta AUROC, 95% CI | Delta Brier, 95% CI |
|---|---:|---:|
| Full width minus old expression Markov | +0.049 [-0.032, +0.135] | -0.067 [-0.095, -0.040] |
| Full width minus spherical width | +0.061 [+0.022, +0.104] | -0.034 [-0.049, -0.019] |
| Full width minus day-2 logistic | +0.069 [+0.022, +0.122] | -0.027 [-0.044, -0.011] |
| RNA blend minus matched full-width flow | +0.0004 [-0.017, +0.018] | +0.011 [+0.001, +0.020] |

Thus finite-width geometry helps this test's fate probability predictions. The
AUROC gain over the old expression Markov model is uncertain. RNA adds no
demonstrated discrimination and worsens Brier error; the reverse-direction
control performs similarly. The logistic comparison concerns this fixed eight-PC
control, not every possible supervised expression classifier.

Confidence intervals condition on this model-selection procedure and prepared
pure-clone cohort. They do not include donor variability, hyperparameter-selection
uncertainty or the bias of excluding bifating clones. All families are reported;
the outer-test winner has not been declared an unbiased universally best model.

## Gradual separation and width

The fitted full-width Gaussian overlap coefficient decreases continuously from
0.804 at day 2 to 0.456 at day 4 and 0.030 at day 6. RMS cloud radii are
mono 2.13 → 2.76 → 2.92 and neutrophil 2.24 → 2.55 → 3.01 in standardized
eight-PC units. This represents overlapping early clouds separating into
distinct distributions while retaining finite spread. It is not discovery of
two fates or of a new biological branching event: cohort identities were supplied.

![Flows and quality](flow-results/flow-comparison.png)

## Future expression quality: a remaining failure

Evaluate predicted day-4/day-6 distributions against actual held-out descendants
of each of the 103 source clones. Energy score is a proper multivariate forecast
score (lower is better). The static Gaussian forecast uses source day-2 branch
affinity and the same training tubes, without simulating a path.

| Forecast | Day-4 energy score | Day-6 energy score |
|---|---:|---:|
| Keep source expression unchanged | 3.136 | 4.020 |
| **Static conditional Gaussian** | **1.702** | **1.839** |
| Full-width flow | 1.818 | 1.930 |
| Full-width flow + RNA | 1.935 | 2.114 |

The flow beats persistence but fails to beat the static conditional forecast.
Clone-centroid MSE agrees: at day 6, 0.874 for full-width flow versus 0.774 for
the static Gaussian and 1.929 for persistence. Therefore improved fate scoring
does not establish accurate intermediate trajectories or full-state generation.
The Gaussian tube assumption can place particles away from the actual curved
cell manifold; latent lineage memory and manifold-aware noise are plausible
next hypotheses, not improvements established by this experiment.

## Numerical checks, time and reproduction

Covariances remain positive definite (minimum eigenvalue 0.115). The analytic
covariance equation residual is below 3e-16. An independent 12,000-particle
known-Gaussian propagation check has maximum mean error 0.013 and covariance
error 0.015. Changing simulation seed or doubling the step size gives full-width
AUROC 0.829–0.834 and Brier 0.168–0.170; the RNA blend remains worse on Brier.

Culture day is supplied during fitting; the model does not infer an absolute
clock from RNA ratios. Improved prediction here does not repair the previous
failed hours-per-Markov-step calibration. A full world model would additionally
need independent time/lineage validation, bifating clones, a better state
distribution model and perturbation tests before causal use.

The complete model-selection, simulation, bootstrap and plotting run took
**69.8 seconds wall time** with four CPU threads. Small tables, plans, figures
and animation are committed. Particle ensembles remain in the external cache.
Run from this directory in the existing recorded environment:

```sh
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 NUMBA_NUM_THREADS=4 \
  timeout 7200 /absolute/cache/venv/bin/python branching_flow.py \
  --cache /absolute/cache --previous /absolute/previous/results \
  --out /absolute/flow-results
OPENBLAS_NUM_THREADS=4 /absolute/cache/venv/bin/python check_flow.py \
  --out /absolute/flow-results
/absolute/cache/venv/bin/python animate_flow.py \
  --cache /absolute/cache --out /absolute/flow-results
```

`/absolute/cache` on this host is
`/mnt/tank/scratch/dsmutin/cache/rna-velocity-validation`.
`--previous` points to the original `rna-velocity/results` directory.
All small per-clone outcomes, validation choices and diagnostics are in
`flow-results/`; the software environment is the previous `results/versions.json`.
