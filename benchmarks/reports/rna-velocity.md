# RNA velocity, gradual lineage separation, and predictive cell-state models

Prepared 4 December 2026. A computational pilot on processed mouse LARRY data, with a literature review and five follow-up hypotheses. All numerical results below were actually computed unless explicitly marked as a proposal or external result.

## Executive summary

A small predictive model is feasible without processing sequencing reads. The strongest result depends on the prediction target. A continuous stochastic flow with a finite, anisotropic branch width gives the best terminal-fate probabilities among the tested models: Brier error **0.1675**, compared with **0.2015** for spherical branches. For forecasting the eight-PC future expression distribution, a simpler model that regresses each clone's future pseudobulk on its initial state performs better: energy scores **1.5755 / 1.7079** at days 4 / 6, compared with **1.8175 / 1.9297** for the flow.

The new pseudobulk result is positive but supports a modest model: conditional regression, rather than a low-rank tensor, improves the future-state forecast. Across both future days its energy error is **7.3% lower** than the static conditional-Gaussian reference and **12.4% lower** than the continuous flow. These are exploratory, paired comparisons on 103 previously used test clones, not independent replication.

RNA velocity has not supplied additional predictive value in this dataset. It fails the matched-clone direction control, worsens Markov-chain probabilities, and does not improve the flow or allowed-state panel. Adding unspliced regulatory-program features also worsens probability error. State-adjusted differential velocity yields no held-out discovery among 20 initial genes, 40 segment–gene tests, or 16 bootstrap-derived graph modules. Late-lineage comparisons lack sufficient expression-state overlap for conditional inference. These findings reject particular implementations on these prepared subsets; they do not establish that RNA velocity is generally uninformative.

## 1. What is measured, and what the original paper already validated

In the original two-variable model, unspliced abundance \(u_g\) precedes spliced abundance \(s_g\):

\[
\frac{du_g}{dt}=\alpha_g-\beta_g u_g,
\qquad
\frac{ds_g}{dt}=\beta_g u_g-\gamma_gs_g=:v_g.
\]

Transcription supplies unspliced molecules at rate \(\alpha_g\), splicing transfers them at rate \(\beta_g\), and degradation removes spliced molecules at rate \(\gamma_g\). Under a fitted steady relationship, a positive residual \(\beta_g u_g-\gamma_gs_g\) suggests expression induction. A negative residual suggests repression. The velocity is a gene-specific derivative estimate, not the total unspliced fraction and not a direct measurement of how mature the cell is. Dynamical extensions relax steady-state assumptions, but still need model and time-scale assumptions. [La Manno et al., 2018](https://doi.org/10.1038/s41586-018-0414-6)

The original authors already studied **mouse bone-marrow neutrophil maturation**, with 3,018 cells in Extended Data Fig. 5f–h. They also examined hippocampal branching, genetic lineage tracing in the Schwann-cell-precursor/chromaffin system, circadian liver data, and metabolic labeling. Thus checking known myeloid marker order is useful, but is not a new validation strategy. Their chromaffin EdU calibration supported a system-specific 2.5–3.8-hour extrapolation scale; it is not a universal clock. The authors' [Supplementary Note 1](https://genetics.bwh.harvard.edu/courses/Biophysics205/Papers/All_papers/LaManno_2018_supp1.pdf) distinguishes the kinetic construction and these validations.

A strong validation asks whether velocity predicts an independently measured future, after controlling for current expression. Correct ordering of known markers is weaker: both a velocity method and an expression-only model may recover it.

### Why a global RNA clock is not identified

If all kinetic rates are multiplied by \(c>0\), the same trajectory can be traversed with a rescaled time coordinate \(t'=t/c\). Snapshot counts alone do not generally fix the conversion to hours. External pulse durations, repeated observations, or experimentally calibrated transitions are needed. See the time-rescaling discussion in [veloVI Supplementary Note 4](https://rcastoragev2.blob.core.windows.net/30852447b8c8feb3c0615411e80f9b1c/41592_2023_1994_MOESM1_ESM.pdf).

## 2. The processed dataset makes an MVP possible, but narrows the claim

We used the [prepared LARRY release](https://figshare.com/articles/dataset/larry_invitro_adata_sub_raw_h5ad/20780344), derived from **mouse in-vitro hematopoiesis**, not human marrow. The original study combines transcriptomes and clonal lineage information. [Weinreb et al., 2020](https://doi.org/10.1126/science.aaw3381)

| Subset | Real cells | Clones | Artificial Centroid rows removed | Download bytes |
|---|---:|---:|---:|---:|
| Monocyte-selected | 1,222 | 124 | 372 | 66,173,538 |
| Neutrophil-selected | 1,093 | 134 | 402 | 60,008,807 |

Both files contain nonnegative integer **spliced and unspliced matrices**, 23,420 genes, culture days 2/4/6, library and starting-population metadata, and clone membership. Publisher MD5 hashes were checked. Real cell barcodes do not overlap across files. The artificial centroid rows were excluded before fitting. No FASTQ/BAM processing or full-atlas download was needed. ConosPanel provides total expression but no paired u/s layers, so it cannot support this experiment.

The two files were selected by eventual clonal fate. **Genuinely bifating clones are absent.** We can predict which selected cohort a clone belongs to, but cannot estimate unbiased fate frequencies in the original progenitor population. Clone-level resampling accounts for captured clonal families, not animal/donor replication. Destructive sampling observes relatives at different days, not one cell repeatedly.

### Evaluation and leakage boundary

The original outer split is 154 training / 104 test clones, stratified by cohort with seed 20261203. Of these, 103 test clones have eligible day-2 undifferentiated source cells. The flow's frozen inner split is 115 training / 39 validation clones. New clone-pseudobulk models require an eligible source and therefore use **113 inner-training / 39 validation / 152 final-training** clones, with the same **103 test clones**. Excluding two training clones follows the source-state rule, not their outcome or prediction quality.

New PCA fits use the relevant training cells only. However, the existing 2,000-HVG/scVelo checkpoint and velocity smoothing use the full cell collection. This is a **transductive** benchmark, and the same outer test set has been inspected in earlier stages. Validation chooses parameters before each family's outer scores; nevertheless, the entire program is exploratory. Bootstrap intervals condition on this prepared cohort and fitted pipeline. They omit donor variation, model-selection uncertainty, and selection of pure-fate clones. They are descriptive intervals across many comparisons, not multiplicity-corrected confirmatory tests.

## 3. Maturation is recognizable; clone-specific direction is not demonstrated

Deterministic and stochastic scVelo models used 2,000 HVGs and 30 PCs. Neighborhoods of 15/30/50 were specified before evaluation. Days, clone IDs and fate labels were excluded from velocity fitting. The direction statistic compares source mean velocity with the later-minus-earlier **unsmoothed, normalized spliced** clone mean:

\[
C_c=\frac{\bar v_{c,t}^{\mathsf T}
 (\bar s_{c,t+\Delta}-\bar s_{c,t})}
 {\|\bar v_{c,t}\|\,\|\bar s_{c,t+\Delta}-\bar s_{c,t}\|}.
\]

The matched null replaces the future clone within the same interval and fate-selected cohort, preserving the global maturation trend. At 30 neighbors:

| Model | True-clone mean cosine, 95% clone CI | Matched future-clone permutation |
|---|---:|---:|
| Deterministic | 0.0410 [0.0360, 0.0462] | 0.0475 |
| Stochastic | 0.0105 [0.0065, 0.0146] | 0.0147 |

Positive average alignment therefore does not demonstrate clone-specific forecasting. The result is qualitatively consistent at all three neighborhoods. The 48-hour sampling gap is also much longer than the local extrapolation that RNA velocity is intended to provide.

Cd34 decreases in both cohorts; Csf1r rises in monocyte-selected cells; Ltf and S100a8 rise late in neutrophil-selected cells; Mpo peaks at day 4. These observations support a plausible maturation landscape. They do not establish that velocity predicts better than expression alone.

![Observed marker trends and RNA phase portraits](../rna-velocity/results/marker-phase-portraits.png)

## 4. A Markov world model separates transition probabilities from time

Represent observed cells as states and allow transitions on expression-neighbor edges. With displacement \(\Delta_{ij}=s_j-s_i\), a directed kernel is

\[
K^{v}_{ij}\propto
\exp\{\cos(v_i,\Delta_{ij})/\tau\},\qquad
T=0.8K^{v}+0.2K^{x},\qquad \tau=0.1.
\]

Rows are normalized; \(K^x\) is expression diffusion. Training day-6 annotated monocytes/neutrophils define absorbing boundaries. With transient block \(Q\) and terminal-fate block \(R\):

\[
B=(I-Q)^{-1}R,\qquad
h=(I-Q)^{-1}\mathbf1,\qquad
h_i^{(k)}=\frac{[(I-Q)^{-1}B_{\cdot k}]_i}{B_{ik}}.
\]

Here \(B_{ik}\) is eventual absorption probability, \(h_i\) expected steps to any terminal, and \(h_i^{(k)}\) expected steps conditional on fate \(k\), where its probability is positive. Code uses sparse linear solves rather than explicitly inverting a dense matrix. A separate three-state analytic chain checks the formulas. This construction is related to [CellRank](https://doi.org/10.1038/s41592-021-01346-6) and [CellRank 2](https://doi.org/10.1038/s41592-024-02303-9), but does not implement their full algorithms.

| Kernel | AUROC | Brier error | Accuracy |
|---|---:|---:|---:|
| Expression only | 0.7849 | 0.2346 | 0.6699 |
| RNA velocity + expression | 0.7517 | 0.3187 | 0.5243 |
| Reversed RNA + expression | 0.7626 | 0.3647 | 0.4854 |

The RNA-versus-expression Brier difference is +0.0841, 95% paired CI [+0.0217,+0.1461]. Thus RNA worsens probability quality in this graph. Reversal retaining similar ranking is another reason not to attribute fate separation to the correct velocity direction.

Of 795 annotated undifferentiated cells, 71 have fate entropy at least 0.9 bits, predominantly at day 4. They are uncertain under this model; calling them verified bipotent branching cells would overinterpret the data.

A fitted global scale of 1.95 hours per graph step gives **21.38-hour** held-out interval MAE, worse than a constant interval baseline's **16.00 hours**. Median U/(S+U) is nonmonotone: mono 0.114 → 0.105 → 0.108; neutrophil 0.111 → 0.088 → 0.096. Neither quantity is a validated maturation clock here.

A more defensible future continuous-time chain would use a generator with off-diagonal \(G_{ij}=\lambda_iT_{ij}\), diagonal \(G_{ii}=-\lambda_i\sum_{j\ne i}T_{ij}\), and \(P(\Delta t)=\exp(\Delta tG)\). State-dependent waiting rates \(\lambda_i\) still require independent time evidence. This extension was not fitted.

## 5. Gradual separation can be modeled with finite-width probability flows

A branching point need not be a single coordinate. We fit overlapping distributions with centers \(\mu_b(t)\) and full covariances \(\Sigma_b(t)\). Their dimensions describe spread in standardized expression-PC space. They do not measure physical cell dimensions or anatomical branch diameter.

For branch \(b\), define an affine drift and anisotropic diffusion:

\[
b_b(z,t)=\dot\mu_b+
\left[\tfrac12\dot\Sigma_b\Sigma_b^{-1}-\kappa I\right](z-\mu_b),
\qquad a_b(t)=2\kappa\Sigma_b.
\]

Gaussian density responsibilities \(r_b(z,t)\) give an Itô process

\[
dZ_t=\sum_b r_b(Z_t,t)b_b(Z_t,t)\,dt+
\operatorname{chol}\!\left(\sum_b r_b(Z_t,t)a_b(t)\right)dW_t.
\]

Means and positive-definite covariances interpolate between days 2/4/6. Equal clone weights prevent large captured families dominating cloud geometry. Covariances use 25% diagonal shrinkage and 0.1I. The covariance identity

\[
\dot\Sigma_b=A_b\Sigma_b+\Sigma_b A_b^{\mathsf T}+a_b
\]

holds for \(A_b=\tfrac12\dot\Sigma_b\Sigma_b^{-1}-\kappa I\). Consequently, without an added RNA term, the interpolated Gaussian mixture is a marginal solution of the Fokker–Planck equation

\[
\partial_t p=-\nabla\!\cdot(bp)+\tfrac12\sum_{ij}\partial_i\partial_j(a_{ij}p).
\]

This borrows moving-optimum/stochastic-trait ideas from evolutionary OU models, rather than fitting a literal speciation process. See [Butler and King](https://doi.org/10.1086/426002) and cellular generative work such as [PRESCIENT](https://doi.org/10.1038/s41467-021-23518-w). Two fate identities are supplied; cell division, extinction and a branching genealogy are not inferred. A probability-mass-conserving SDE cannot by itself recover population growth.

![Finite-width flow simulation](../rna-velocity/flow-results/gradual-branching.gif)

### Finite-width geometry improves fate probabilities

Validation selected eight PCs and \(\kappa=0.2\) per culture day. The flow uses 256 particles per source cell and 0.125-day Euler steps. A positive-RNA family selected a 0.5 blend with a training-fitted RBF approximation of the log-coordinate RNA field. Reversing that field uses the same parameters.

| Model | AUROC | Brier error |
|---|---:|---:|
| Spherical-width flow | 0.7736 | 0.2015 |
| **Full-width flow** | **0.8343** | **0.1675** |
| Full width + RNA | 0.8347 | 0.1782 |
| Full width + reversed RNA | 0.8374 | 0.1740 |
| Eight-PC day-2 logistic control | 0.7649 | 0.1948 |

Full width reduces Brier error by **16.9%** relative to the matched spherical-width model: paired difference −0.0340 [−0.0492,−0.0190]. Relative to the old expression Markov pipeline, the reduction is 28.6%, but that comparison also changes supervision: the flow learns culture times and training-clone fate cohorts. It cannot isolate geometry alone. The matched spherical/full comparison is the stronger evidence.

Adding RNA increases Brier error by 0.0107 [0.0007,0.0203]. Gaussian overlap decreases smoothly from 0.804 to 0.456 to 0.030 across days 2/4/6. RMS radii increase from about 2.1–2.2 to 2.9–3.0 PC units. This represents gradual separation of fitted distributions, not discovery of new fates. Numerical covariance residuals are below 3e−16; an independent known-Gaussian propagation check has maximum mean/covariance errors 0.013/0.015. Step-size and seed checks leave the interpretation unchanged.

### Fate accuracy does not establish a full world model

The energy score evaluates a predicted distribution \(P\) against a future state \(y\):

\[
\mathrm{ES}(P,y)=\mathbb E\|X-y\|-\tfrac12\mathbb E\|X-X'\|,
\quad X,X'\overset{\mathrm{iid}}\sim P.
\]

All distributional and centroid scores use eight standardized training PCs, not reconstruction of every gene or protein. We average the score over observed descendants within each clone and then equally over clones. It rewards both accuracy and appropriate distributional spread. Lower is better. Centroid MSE separately measures the future clone mean; a good centroid alone does not establish a good distribution.

The initial flow forecast beats keeping expression fixed but loses to a static mixture of the same training Gaussian tubes, conditioned on source branch affinity. Thus it improved fate probabilities without improving the eight-PC future-state distribution. This failure motivated the new pseudobulk and panel experiments below.

## 6. Five follow-up hypotheses and their mathematical implementations

The [pre-result plan](../rna-velocity/HYPOTHESIS_PLAN.md) specifies the feature sets, search grids and endpoints. All families, including negative outcomes, are retained.

### H1. Regulatory programs are measurable; intracellular localization is not present in LARRY

Unspliced RNA is typically associated with nuclear processing. However, **spliced RNA can remain in the nucleus**. Splicing status, nuclear/cytoplasmic location, protein activity, and cell developmental maturity are distinct variables. Compartment-resolved SLAM-seq directly measures export and degradation and finds substantial mature nuclear residence in its studied cells. This does not imply identical rates in hematopoietic cells. [Müller et al., 2024](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1012059)

An explicit three-compartment model makes the distinction clear:

\[
\dot u_n=\alpha-(\beta+\delta_u)u_n,
\quad\dot s_n=\beta u_n-(\kappa+\delta_n)s_n,
\quad\dot s_c=\kappa s_n-\gamma_c s_c.
\]

When observed spliced RNA is \(S=s_n+s_c\), export cancels from its total derivative:

\[
\dot S=\beta u_n-\delta_ns_n-\gamma_cs_c.
\]

Whole-cell u/s matrices cannot generally identify the mature nuclear fraction or export rate \(\kappa\). LARRY has no measured compartment assignment or spatial coordinates, so direct spatial verification is **NOT_ELIGIBLE**, rather than a negative biological result.

A feasible processed spatial alternative already exists: [Xia et al., MERFISH, 2019](https://doi.org/10.1073/pnas.1912459116) used nuclear/cytoplasmic counts to infer export-based expression dynamics, with processed total/nuclear matrices in Datasets S12/S14. Its equation \(\dot C=\kappa N-\gamma C\) describes a different observation model from intron-based velocity. This is an appropriate next spatial MVP, not an experiment executed here.

For a small computable proxy, we defined six programs before scoring: neutrophil regulators (Gfi1/Cebpa/Cebpe), monocyte regulators (Irf8/Klf4/Zeb2/Csf1r), neutrophil effectors (Mpo/Elane/Ltf/S100a8/S100a9/Camp), monocyte effectors (Lyz2/Ctss/Tyrobp/Lst1/Fcer1g), stem genes (Cd34/Kit/Hlf/Gata2), and cycling genes (Mki67/Top2a). Antagonistic Irf8/Gfi1 regulatory biology is supported by perturbation and ChIP evidence in [Olsson et al., 2016](https://pubmed.ncbi.nlm.nih.gov/27580035/). The full curated list is a practical representation, not a reconstruction of every direct regulatory edge. Spi1 was absent under that symbol and was not silently substituted.

Counts are library-normalized separately for S/U, log-transformed, averaged within programs and then within source clone. Logistic regularization is selected on validation Brier. S-only programs give Brier **0.2181**; S+U gives **0.2435**. The increase is 0.0254 [0.0034,0.0494]. Adding U does not improve this compact classifier. Expression-derived scores do not establish protein signaling activity; a genuine intracellular signaling graph would need appropriate activity/perturbation evidence.

### H2. Pseudobulk improves future-state prediction, but low-rank tensor compression loses information

Original **scITD** decomposes donor × cell-type × gene pseudobulk tensors, seeking coordinated multicellular programs. It is not a temporal transition model. LARRY lacks its donor-by-cell-type design, so the experiment is **scITD-inspired**, not a reproduction of scITD. [Mitchel et al.](https://www.nature.com/articles/s41587-024-02411-z), [software](https://github.com/kharchenkolab/scITD)

We instead construct a clone × day × eight-PC tensor from observed clone means. A centered low-rank model writes

\[
T_{ctp}\approx M_{tp}+\sum_{r=1}^{R}a_{cr}W_{rtp},
\qquad W_{rtp}=\sum_{k=1}^{K}H_{rkp}Q_{tk}.
\]

HOSVD supplies a time basis and clone patterns from training clones. New-clone factors use **only its day-2 fiber**:

\[
\hat a_c=(W_2W_2^{\mathsf T}+\lambda I)^{-1}W_2(z_{c2}-M_2),
\qquad\hat z_{ct}=M_t+W_t^{\mathsf T}\hat a_c.
\]

Validation selects clone rank 2, time rank 3 and latent ridge 0.1 from the declared grid. Time rank 3 retains the full observed three-day axis; this winner does not support strong temporal compression.

A matched simpler control directly regresses the two future fibers on the initial one:

\[
\hat Y_c=b+z_{c2}A,\qquad
\hat A=\arg\min_A\sum_c\|Y_c-b-z_{c2}A\|^2+\lambda\|A\|_F^2,
\quad Y_c=(z_{c4},z_{c6}).
\]

Validation selects ridge 10. Training residual covariance plus equal-clone within-day covariance supplies Gaussian forecast uncertainty, with diagonal shrinkage and a small positive-definite floor. No test future state is used to fit either model. These forecasts learn paired clonal futures, more information than the old cohort-marginal flow. That supervision is useful, but it is not evidence that RNA caused the improvement.

The conditional ridge model beats tensor completion in two-day mean energy score by **0.1905**, 95% paired CI [0.1224,0.2744]. Against the static Gaussian, its mean energy change is **−0.1284 [−0.1653,−0.0927]**. Against full-width flow it is **−0.2320 [−0.2974,−0.1690]**. Positive progress therefore comes from learning an expression-conditioned clonal future without forcing a two-pattern representation.

This is a distributional forecast at observed days, not validated reconstruction of unsampled intermediate states. Simulating pseudobulk cannot create ground truth in temporal gaps. A future tensor/Markov combination could regularize latent transition operators, but no such operator has been fitted or validated here.

### H3. A panel of empirically supported future states is useful, but RNA vetoes do not help

An allowed-state panel restricts support to training-clone future cells. For query source mean \(z\), training clone \(c\) has source \(x_c\), future mean \(m_{c6}\), and empirical future distribution \(\hat P_{ct}\). Its weight is

\[
w_c(z,v)\propto
\exp\left[-\frac{\|z-x_c\|^2}{2h^2}
-\lambda\max\{0,-\cos(v,m_{c6}-z)\}^2\right],
\qquad P_t(\cdot\mid z)=\sum_cw_c\hat P_{ct}.
\]

The second term only penalizes moves opposing RNA direction. It does not force alignment with every small RNA fluctuation. \(\lambda=0\) supplies the expression-only control. Clone weights sum to one and cells are sampled equally within each selected clone, preserving observed non-Gaussian future support. The same day-6-based clone weighting is used for day 4; this is a discrete conditional forecast with clonal memory, not a fitted local transition generator.

Validation selects bandwidth 0.5 times the training median fifth-neighbor distance. The positive-RNA family selects \(\lambda=8\). The reversed-RNA control uses these parameters without retuning. Brier errors are **0.2165** for expression-only, **0.2214** for RNA, and **0.2219** for reversed RNA. The RNA-versus-expression increase, 0.0049 [−0.0015,0.0117], does not demonstrate improvement. Two-day mean energy error increases by 0.0175 [0.0012,0.0350].

The panel's centroid MSE is lower than the static Gaussian's by 0.0867 [0.0297,0.1471], but its energy improvement interval includes zero. It also loses to the finite-width flow on fate Brier. A panel is promising as a conservative support constraint for future expressions, not a replacement winner across all endpoints. Observed states are a sampling-dependent support library, not the complete set of biologically allowed states; hard exclusion could remove rare unseen transitions.

### H4. Differential velocity must separate state composition from kinetic change

A condition-specific velocity contrast should ideally compare \(v_g(z,\mathrm{condition})\) at the same state \(z\), using independent donors or perturbation replicates. Related methods already exist: [scVelo differential kinetics](https://scvelo.readthedocs.io/en/stable/DifferentialKinetics.html) tests heterogeneous kinetic fits; [VeloCycle](https://www.nature.com/articles/s41592-024-02471-8) performs probabilistic velocity comparisons on a cell-cycle manifold. Neither establishes that cell-level tests are valid donor-level condition tests.

Our data support only **association with eventual fate cohort**, conditional on measured initial state. For clone \(c\) and gene \(g\), fit

\[
\bar v_{cg}=C_c\theta_g+\eta_g y_c+\epsilon_{cg},
\quad
\hat\eta_g=\frac{y^{\mathsf T}M_C\bar v_g}{y^{\mathsf T}M_Cy},
\quad M_C=I-C(C^{\mathsf T}C)^{\dagger}C^{\mathsf T}.
\]

Controls include an intercept, eight expression PCs, log spliced/unspliced depths and starting-population composition. The 20 genes with largest absolute adjusted training coefficients are frozen before held-out gene estimates. We then permute test-clone cohort labels 2,000 times within four coarse expression strata and apply BH across those 20 tests.

**Fourteen of twenty effect signs agree; none has BH q < 0.05** (minimum q = 0.220). Zeb2, for example, changes sign. Angpt1, Fut8 and Ankrd10 have nominal associations but do not survive the stated correction. There is no replicated differential-velocity discovery to report. Coarse-stratum exchangeability, linear adjustment, transductive smoothing and lack of donor replicates further limit inference; these q values should not be read as confirmatory biological evidence.

### Segmenting the differential-velocity test exposes an overlap problem

The approved extension separates measured culture days and four expression neighborhoods. Expression segments are KMeans clusters fitted on training eight-PC states with equal-clone weights; test cells are assigned to those fixed centers. Velocity and covariates are averaged per clone within each segment. Gene selection remains training-only. We require at least 15 training and eight test clones per fate, sufficient residual degrees of freedom, and at least 50% of test clones with training-fitted propensity between 0.1 and 0.9. The propensity predicts fate cohort from current expression and nuisance covariates; its overlap is a diagnostic of whether a conditional comparison has empirical support.

| Segment | Test clones, mono / neutrophil | State-overlap fraction | Status |
|---|---:|---:|---|
| Day 2, undifferentiated | 50 / 53 | 0.796 | ELIGIBLE |
| Day 4 | 50 / 53 | 0.359 | INSUFFICIENT_OVERLAP |
| Day 6 | 50 / 53 | 0.010 | INSUFFICIENT_OVERLAP |
| Expression 0 | 43 / 4 | NA | INSUFFICIENT_DATA |
| Expression 1 | 13 / 51 | 0.313 | INSUFFICIENT_OVERLAP |
| Expression 2 | 47 / 37 | 0.714 | ELIGIBLE |
| Expression 3 | 42 / 36 | 0.064 | INSUFFICIENT_OVERLAP |

At late days the two selected lineages already occupy different expression states. A regression coefficient contrasting their velocities at the same state would therefore depend heavily on extrapolation. This is not evidence that late differential kinetics are absent; the proposed conditional contrast is inadequately identified in these observations.

Two eligible segments provide 40 frozen gene–segment tests, using studentized adjusted effects and the same whole-clone permutation across segments. Neither global BH nor permutation max-|t| yields a discovery. The smallest nominal p is 0.015 for Dtl in expression segment 2; BH q is 0.300 and max-|t| p is 0.542. Trps1 and Rbl1 are also nominal candidates, not corrected findings. The [segment plan](../rna-velocity/SEGMENT_PLAN.md), [coverage/overlap table](../rna-velocity/segment-results/segment-eligibility.csv), and [gene–segment results](../rna-velocity/segment-results/differential-results.csv) preserve all tested and excluded segments.

### H5. Bootstrap-derived graph modules test collective velocity activity

The separate user-requested hypothesis borrows the idea of group-relevant connected graph features from [MetaFX](https://github.com/ctlab/metafx), which extracts interpretable metagenomic features from de Bruijn-graph components. Here vertices are genes, edges are training coexpression relationships, and the signal is a normalized RNA-velocity derivative. This is a new small adaptation, not MetaFX itself and not a biological interaction graph. [Ivanov et al., 2026](https://doi.org/10.1093/bioinformatics/btag018)

Within each eligible segment, construct a training-only graph over the 441 fitted velocity genes. An edge requires positive spliced-expression correlation at least 0.30 and membership in either endpoint's five nearest positive-correlation neighbors. Normalize velocity by its training state/depth/starting-population nuisance fit and residual standard deviation:

\[
r_{cg}=\frac{\bar v_{cg}-C_c\hat\theta_g}{\hat\sigma_g},
\qquad
A_{cM}=\frac{s_M}{|M|}\sum_{g\in M}r_{cg},
\]

where the training sign \(s_M\in\{-1,1\}\) orients the module. Three hundred stratified training-clone bootstraps refit the adjusted cohort contrast. Genes need at least 90% bootstrap sign agreement and an 80% percentile coefficient interval excluding zero. Within each sign, connected components of 3–60 qualifying genes become candidates. These thresholds express training stability, not multiple-testing-controlled discovery. No test result changes module membership.

The extraction yields **nine day-2 modules and seven expression-segment-2 modules**, with three to seven genes each. All 16 are frozen and tested on held-out clones. None passes BH or max-|t| correction. The nominal signed-activity candidate Trp53/Stil/Srpk2 in expression segment 2 has effect 0.308 training-SD units, permutation p = 0.0415, BH q = 0.208 and max-|t| p = 0.428 across the primary 16 modules. It is not a validated differential program. Some pointwise bootstrap intervals exclude zero, but they do not supply a multiplicity-adjusted discovery.

The graph was fixed during the initial activity bootstraps, so those bootstraps do not establish topology stability. A separate post-selection robustness diagnostic resamples training clones, reconstructs the correlation graph and measures whether each frozen module remains connected. Connectivity recovery ranges from **0% to 54.7%**, and no module reaches an 80% recovery criterion. Even the largest seven-gene component has zero complete-connectivity recovery in these bootstraps. The initial extraction therefore yields modules of sign-stable genes on one fitted graph, not topologically stable subgraphs. Frequencies are descriptive and were not used to filter modules after test inspection. [Topology-bootstrap results](../rna-velocity/subgraph-results/topology-bootstrap.csv)

#### An explicit normalized velocity-mass diagnostic

Signed derivatives are not nonnegative abundance counts. To address the proposed abundance interpretation, we also compute a module's share of direction-oriented positive residual velocity:

\[
F_{cM}=\frac{\sum_{g\in M}\max(0,s_Mr_{cg})}
{\sum_{g\in G}\max(0,s_Mr_{cg})}.
\]

This fraction lies in [0,1] and normalizes total velocity activity across the 441 genes. It is compositional kinetic-model activity, not molecule number, cell abundance, or physical flux. The training nuisance transformation is applied consistently to test inputs before computing the fraction. Signed scores are also re-adjusted within test clones when estimating their conditional association.

This secondary diagnostic was added **after inspecting the primary signed-module results**; its timing is recorded in the [hypothesis plan](../rna-velocity/SUBGRAPH_PLAN.md). It is explicitly exploratory. Module membership, graph thresholds and eligible segments stay frozen. Both endpoints are reported under one 32-test BH/max-|t| family. **No discovery survives**; the minimum joint BH q is **0.297**. The smallest nominal p, 0.010 for the Pik3r5/Fbxl5/Cyp4v3 module's mass share, has an effect opposite to its training orientation. Dlk1/C77080/Vamp5 has a positive held-out mass-share contrast of 0.00482 (0.482 percentage points), nominal p = 0.024, but also fails the joint correction. These are candidates for an independent dataset, not positive confirmations.

An expression-only module-score control is exported for the primary test. This compares the same genes' state abundance with their velocity activity; it is not a test of literal cell-count differential abundance. A cell-state neighborhood-abundance analysis would be a different hypothesis and would require adequate independent sample replication.

![Segment coverage, held-out module effects and a training-derived connected subgraph](../rna-velocity/subgraph-results/segment-subgraph-comparison.png)

The useful methodological result is that connected feature extraction from one training graph is feasible, but neither robust subgraph topology nor corrected held-out differential velocity is established. The [frozen modules](../rna-velocity/subgraph-results/frozen-modules.json), [primary held-out effects](../rna-velocity/subgraph-results/heldout-module-results.csv), and [joint normalized effects](../rna-velocity/subgraph-results/joint-normalized-results.csv) expose both successes of extraction and failures of confirmation. Coarse-stratum exchangeability, linear adjustment, pure-fate selection and shared smoothing remain limitations of every p-value here.

## 7. Comparing prediction targets prevents a misleading winner

| Forecast | Fate Brier ↓ | Fate AUROC ↑ | Day-4 energy ↓ | Day-6 energy ↓ | Day-6 centroid MSE ↓ |
|---|---:|---:|---:|---:|---:|
| **Full-width flow** | **0.1675** | **0.8343** | 1.8175 | 1.9297 | 0.8740 |
| Full width + RNA | 0.1782 | 0.8347 | 1.9348 | 2.1142 | 1.0498 |
| **Conditional ridge** | 0.1891 | 0.7789 | **1.5755** | **1.7079** | **0.6442** |
| Tensor completion | 0.2077 | 0.7521 | 1.7130 | 1.9513 | 0.9131 |
| Empirical expression panel | 0.2165 | 0.7309 | 1.6352 | 1.7811 | 0.6820 |
| Panel + RNA veto | 0.2214 | 0.7192 | 1.6481 | 1.8032 | 0.6968 |
| Static conditional Gaussian | NA | NA | 1.7015 | 1.8386 | 0.7737 |
| Keep source expression | NA | NA | 3.1358 | 4.0202 | 1.9290 |

Fate probabilities for ridge/tensor forecasts are the average day-6 Gaussian-tube branch affinity of forecast samples. They are not direct logistic predictions, so different fate scores do not imply inconsistent future-expression evaluation. The static Gaussian baseline conditions on average source-cell branch affinity. Its reported centroid MSE uses the Monte Carlo sample mean, whereas new ridge/tensor/panel centroid MSE uses the exact predicted mean. Small differences in centroid MSE therefore include sampling error; the distributional energy comparison is the cleaner common endpoint. Scores use 256 forecast samples per clone/day.

![Follow-up quality comparisons](../rna-velocity/hypothesis-results/followup-comparison.png)

Brier is \(n^{-1}\sum_c(p_c-y_c)^2\). It measures probability error jointly influenced by calibration and discrimination. AUROC measures ranking. Neither establishes accurate intracellular rates, causal interventions, or a physical clock. The finite-width model and conditional ridge should be retained for their respective endpoints, pending evaluation on independent bifating clones and experiments.

## 8. Data that could strengthen the next test

**Myeloid branching:** use prepared LARRY clones that actually produce both outcomes, with a new held-out split. Predict their descendant fate fractions rather than a selected pure-cohort label. Keep expression-only, reverse-RNA and paired-future controls. Success requires improvement beyond expression and appropriate calibration on mixed-fate clones.

**Physical RNA rates:** the [Dynamo hematopoiesis tutorial](https://dynamo-release.readthedocs.io/en/latest/tutorials/notebooks/tutorial_hsc_velocity.html) documents a processed 1,947-cell object with new/total and spliced/unspliced layers. Its 3/5-hour `time` values denote metabolic-label pulse durations at culture days 7/10, not developmental ages. This is a strong small candidate for independently comparing kinetic estimates. The attempted download encountered an access challenge; no result from it is claimed.

**Spatial export:** MERFISH total/nuclear processed matrices can test an export model directly. They cannot automatically validate intron-based kinetic rates. Pairing compartment counts with metabolic pulses would identify more parameters than either alone.

**A receptor checkpoint:** V(D)J rearrangement is a B/T-lymphocyte process, not the monocyte/neutrophil decision. Productive heavy/light chains and surface IgM provide useful B-cell checkpoints, but missing captured contigs do not prove absent rearrangement. The [fetal immune atlas](https://developmentcellatlas.cellgeni.sanger.ac.uk/fetal-immune/) supplies paired RNA/receptor objects; a small object with both receptor annotations and verified u/s layers was not established here. [Yang et al., 2026](https://doi.org/10.1038/s42003-026-09515-z) combine scVDJ and velocity but report difficult early BCR capture. The [lifespan marrow atlas](https://doi.org/10.1038/s41588-026-02836-z), published 2 December 2026, is another candidate, not an executed analysis. A checkpoint test should reserve receptor/protein evidence for evaluation and exclude its defining genes from fitted velocity features to avoid circular validation.

## 9. Reproduction and evidence

The original four-concept follow-up run took **92.3 seconds wall time** with four CPU threads. Segment tests and subgraph/topology diagnostics are additional small-matrix runs; their wall times were not separately instrumented. Earlier core MVP and flow runs took approximately 80 and 69.8 seconds respectively; downloads, installation and review are separate. No large raw sequencing workflow or GPU training was used.

From the repository root, with the existing processed-data cache:

```sh
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 NUMBA_NUM_THREADS=4
export MPLCONFIGDIR=/mnt/tank/scratch/dsmutin/cache/rna-velocity-validation/mpl
/mnt/tank/scratch/dsmutin/cache/rna-velocity-validation/venv/bin/python \
  benchmarks/rna-velocity/followup_hypotheses.py \
  --cache /mnt/tank/scratch/dsmutin/cache/rna-velocity-validation \
  --out benchmarks/rna-velocity/hypothesis-results
/mnt/tank/scratch/dsmutin/cache/rna-velocity-validation/venv/bin/python \
  benchmarks/rna-velocity/inspect_followup.py
```

The original [MVP reproduction instructions](../rna-velocity/README.md), [MVP methods/results](../rna-velocity/REPORT.md), [flow methods/results](../rna-velocity/FLOW_REPORT.md), [new frozen selections](../rna-velocity/hypothesis-results/frozen-selections.json), [held-out predictions](../rna-velocity/hypothesis-results/heldout-predictions.csv), [paired comparisons](../rna-velocity/hypothesis-results/paired-comparisons.csv), [future-state scores](../rna-velocity/hypothesis-results/future-scores.csv), and [differential results](../rna-velocity/hypothesis-results/differential-results.csv) provide inspectable evidence. Checks recompute metrics from per-clone predictions, verify clone separation and probability bounds, and check latent conditioning and frozen differential-gene identities.

Environment: Python 3.13; scVelo 0.3.4; Scanpy 1.12.2; AnnData 0.13.0; NumPy 2.3.5; SciPy 1.17.1; pandas 2.3.3; scikit-learn 1.7.2. Large matrices and particle ensembles remain in the external cache, outside Git.

The next substantive improvement should be judged on an independent, mixed-fate or metabolically labeled experiment. On current evidence, preserve the successful geometry and pseudobulk forecasts, while treating RNA direction as an unproven additional constraint.
