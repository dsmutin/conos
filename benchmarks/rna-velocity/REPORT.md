# RNA velocity validation and a minimal Markov cell model

Both proposed directions are feasible on prepared matrices. This MVP recovers a
recognizable maturation landscape and computes fate probabilities, but does not
show added predictive value from RNA velocity over expression similarity. A global
conversion of graph steps into hours fails the held-out baseline comparison.

## What the original authors already tested

[La Manno et al., Nature 2018](https://doi.org/10.1038/s41586-018-0414-6), with Peter
Kharchenko as a corresponding author, already analyzed mouse bone marrow
neutrophil maturation (Extended Data Fig. 5f–h, 3,018 cells; GSE109989). Their
demonstration follows dividing precursors toward mature/activated neutrophils,
including phase portraits and spliced/unspliced residuals. Thus, agreement with
known myeloid maturation is not a new validation idea.

They also used time-resolved mouse liver circadian expression, metabolic RNA
labeling, and Schwann-cell-precursor-to-chromaffin differentiation with genetic
lineage tracing. EdU pulse labeling supplied an experimental calibration of the
chromaffin differentiation rate, yielding a system-specific extrapolation scale
of approximately 2.5–3.8 hours. Their hippocampal example explicitly examines
branching neuronal and glial trajectories. These validations have different
strengths: known marker topology is weaker evidence than lineage or time labels.

The kinetic model is described in the authors'
[Supplementary Note 1](https://genetics.bwh.harvard.edu/courses/Biophysics205/Papers/All_papers/LaManno_2018_supp1.pdf):

\[
du_g/dt=\alpha_g-\beta_g u_g,\qquad
ds_g/dt=\beta_g u_g-\gamma_gs_g.
\]

Spliced RNA is the current expression state; excess unspliced RNA relative to a
gene's fitted equilibrium suggests induction, and a deficit suggests repression.
It is the gene-specific residual, not the total U/S ratio, that informs velocity.
RNA maturity and cellular developmental maturity are different variables.

## Inputs actually inspected and used

[LARRY prepared release, Figshare 20780344](https://figshare.com/articles/dataset/larry_invitro_adata_sub_raw_h5ad/20780344)
contains counts, days and clonal barcodes. Original biology:
[Weinreb et al., Science 2020](https://doi.org/10.1126/science.aaw3381), mouse
in-vitro hematopoiesis. Some later secondary descriptions incorrectly call this
human. The small files are also exposed by the
[Pyro-Velocity data loader](https://pyrovelocity.readthedocs.io/en/latest/_modules/pyrovelocity/data.html).

| Prepared subset | Download | Real cells | Clones | Artificial rows excluded |
|---|---:|---:|---:|---:|
| Monocyte-selected | 66,173,538 bytes | 1,222 | 124 | 372 |
| Neutrophil-selected | 60,008,807 bytes | 1,093 | 134 | 402 |

Both contain nonnegative integer spliced/unspliced counts for 23,420 genes,
observations at days 2/4/6, library, well and starting-population metadata, and
one clone membership per real cell. Publisher MD5 hashes match. No overlapping
real cell barcodes occur between subsets. No new cell-level filtering was applied;
the authors' prepared-cell selection is retained. Low unspliced depths and capture
partition differences remain limitations. The full 1.53 GB LARRY file was not used.
ConosPanel's total-expression matrices cannot replace these paired layers.

The release selects clones by their eventual fate. It therefore supplies a useful
small test of two known terminal outcomes, but excludes genuinely bifating clones
and cannot measure population-wide probability calibration at fate choice.
Clones are the resampling units; they are not independent animal/donor replicates.

## Direction and maturation checks

scVelo deterministic and stochastic models were fit on 2,000 HVGs with 30 PCs.
Neighbor counts 15/30/50 were declared before results; no best setting was selected.
Days, clone IDs and fate labels were excluded from velocity fitting and graph
construction. Primary direction scores compare mean source velocity with later
minus earlier mean normalized, unsmoothed spliced expression for the same clone.
Smoothed targets are a secondary analysis. Adjacent observed sampling intervals
are 48 hours, much longer than instantaneous RNA-velocity extrapolation.

At 30 neighbors, clone-averaged cosine alignment is:

| Model | True clone, raw target (95% clone bootstrap CI) | Matched future-clone permutation |
|---|---:|---:|
| Deterministic | 0.0410 [0.0360, 0.0462] | 0.0475 |
| Stochastic | 0.0105 [0.0065, 0.0146] | 0.0147 |

Alignment is positive in 83% and 65% of clone averages respectively. However,
future clones permuted within sampling interval and fate-selected cohort perform
at least as well. This supports broad directional compatibility but supplies no
evidence of clone-specific future prediction. Matched permutations deliberately
preserve the global maturation trend, so this is not a test against completely
random biological directions. Shared source measurement, normalization and
transductive smoothing can also contribute to positive scores. The same qualitative
result holds at all three neighborhood sizes and with smoothed targets.

The descriptive marker panel shows Cd34 decreasing in both cohorts, late Ltf and
S100a8 induction in the neutrophil cohort, and Csf1r enrichment in the monocyte
cohort. Mpo peaks at day 4 in neutrophil-selected cells. These trends establish a
plausible maturation landscape, not independent validation of velocity.

![Marker phase portraits](results/marker-phase-portraits.png)

## Markov model, held-out fate and candidate branching region

The proposed cell-world-model idea closely overlaps
[CellRank](https://doi.org/10.1038/s41592-021-01346-6) and
[CellRank 2](https://doi.org/10.1038/s41592-024-02303-9). This MVP is a transparent
small implementation inspired by that approach, not the full CellRank algorithm.

The state space is the observed cells. On expression-neighbor edges, a fixed
softmax of cosine alignment with velocity gives a directed kernel. The transition
matrix mixes 80% directed kernel and 20% expression diffusion. Terminal boundary
sets are annotated day-6 monocytes and neutrophils from training clones only.
With transient block Q and terminal block R:

\[
B=(I-Q)^{-1}R,\qquad h=(I-Q)^{-1}\mathbf1.
\]

B gives eventual fate probabilities; h gives expected graph steps to either
terminal. Conditional expected steps to each fate and hitting probabilities by
1/5/20/100 steps are also exported. Sparse linear solves avoid dense inversion.
Probability sums agree with one within 7e-15. An analytic three-state chain
independently checks probability and conditional-time formulas.

Clones were split 60/40 within cohort, seed 20261203. Evaluation uses 103 held-out
clones with day-2 undifferentiated cells and known day-6 outcome. Expression from
all cells enters this transductive graph; held-out clone outcomes do not enter
the kernel or terminal sets. Thus this is not generalization to unseen donors,
unseen cells, or unobserved states.

| Transition model | Held-out AUROC | Brier error, lower is better | Accuracy at 0.5 |
|---|---:|---:|---:|
| Velocity + diffusion | 0.752 | 0.319 | 0.524 |
| Expression diffusion only | 0.785 | 0.235 | 0.670 |
| Reversed velocity + diffusion | 0.763 | 0.365 | 0.485 |

Paired clone bootstrap: velocity minus diffusion AUROC difference is -0.033
(95% CI -0.088 to +0.020); there is no demonstrated gain. Brier error increases
by 0.084 (95% CI +0.022 to +0.146). The similar ranking after velocity reversal
shows that this graph's fate separation cannot be credited to correct RNA direction.

Among 795 annotated undifferentiated cells, 71 have fate entropy at least 0.9 bits:
67 at day 4 and 4 at day 2. Their IDs are exported as candidate ambiguous
progenitors. High entropy is model uncertainty; it does not demonstrate a true
branch point or prove both fates are available to those cells.

![MVP overview](results/mvp-overview.png)

## Attempted time calibration

A single hours-per-step coefficient was fitted on training-clone mean step
decreases over observed 48/96-hour intervals, including negative step changes.
Held-out interval reconstruction is retrospective, not prospective measurement of
time to a particular cell's fate.

For the velocity chain, the coefficient is 1.95 hours per step. Held-out mean
absolute interval error is **21.38 hours**, versus **16.00 hours** for the constant
training-median interval baseline. Diffusion and reversed chains also fail this
comparison. Do not interpret the coefficient as a validated biological clock.

Median raw U/(S+U) is nonmonotone: mono 0.114 → 0.105 → 0.108; neutrophil
0.111 → 0.088 → 0.096. Clone/day-mean correlation with day is only -0.065 and
-0.215, respectively. A universal maturation clock based on this fraction is
unsupported here. Absolute velocity also has a kinetic time-scale ambiguity;
[veloVI Supplementary Note 4](https://rcastoragev2.blob.core.windows.net/30852447b8c8feb3c0615411e80f9b1c/41592_2023_1994_MOESM1_ESM.pdf)
explains the parameter/time rescaling issue.

## V(D)J checkpoint and better follow-up data

V(D)J concerns B/T lymphocytes, not the monocyte/neutrophil branch. Useful B-cell
checkpoints are productive heavy-chain rearrangement/pre-BCR signaling followed
by productive light-chain rearrangement and surface IgM in immature B cells.
Absence of a captured receptor contig does not prove absence of recombination.
Receptor rearrangement status is also not a timestamp or a general developmental
clock. Surface/protein and productive-chain evidence should be considered together;
exclude immunoglobulin/checkpoint genes from velocity features when using them as
independent evaluation endpoints, and assess within donor and cell-cycle strata.

| Candidate | Verified evidence | MVP suitability |
|---|---|---|
| [Fetal immune atlas](https://developmentcellatlas.cellgeni.sanger.ac.uk/fetal-immune/) | Downloadable paired RNA+BCR and RNA+TCR H5ADs | Ready receptor objects exist; spliced/unspliced layers not verified. BCR object is 1,313,468,300 bytes; metadata range inspection timed out. No full download or raw processing. |
| [Human B-cell development, Yang et al. 2026](https://doi.org/10.1038/s42003-026-09515-z) | Authors perform both scVDJ and RNA velocity; early B-cell BCR capture is low | Relevant biology, but a small publicly downloadable object combining both splicing layers and receptor status was not established in this audit. |
| [Lifespan bone-marrow B-cell atlas, published 2 Dec 2026](https://doi.org/10.1038/s41588-026-02836-z) | Transcriptomic and VDJ releases E-MTAB-17252 / E-MTAB-17239, developmental B-cell states | Strong checkpoint candidate; ready u/s layers not confirmed. The full atlas is beyond this MVP. |
| [Dynamo scNT-seq hematopoiesis tutorial](https://dynamo-release.readthedocs.io/en/latest/tutorials/notebooks/tutorial_hsc_velocity.html) | Prepared 1,947-cell H5AD with **new, total, spliced, unspliced** layers; labeling pulses 3/5 hours at culture days 7/10 | Best small follow-up for kinetic calibration. Tutorial `time` is **pulse duration**, not developmental age. Count matrices exist; download attempt hit a Figshare challenge, so this dataset was not run. |

For a next MVP, prioritize either a small bifating LARRY subset with clone-held-out
calibration, or the prepared metabolic-labeling matrices for an independent kinetic
comparison. Preserve expression-only diffusion as a baseline. A continuous-time
generator with state-dependent waiting rates, calibrated on actual intervals, is a
more defensible extension than multiplying all graph steps by one constant.
Metabolic RNA kinetics and whole-cell developmental waiting times still need
separate validation. Neither the current Markov graph nor a fitted neural vector
field alone supports causal perturbation forecasts.

## Artifacts and execution

See [README.md](README.md) for exact commands. Versions, checksums, parameters,
input manifest, per-clone direction scores, held-out fate predictions, paired
bootstrap comparisons, marker trends, ambiguity IDs and clock errors are in
`results/`. Large count objects and sparse kernels remain in the external cache.
Main run: ~80 seconds, four CPU threads; no raw-read processing, GPU training or
large atlas was required. Results are exploratory and specific to the prepared
pure-clone mouse in-vitro subsets; they do not establish that RNA velocity is
generally invalid or that a different velocity estimator could not help.
