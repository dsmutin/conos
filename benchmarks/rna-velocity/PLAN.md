# RNA velocity and Markov fate MVP

## Starting-point assessment

Observed: ConosPanel provides ordinary gene counts, not paired spliced/unspliced
counts. It cannot support velocity without reprocessing alignments, which is out
of scope. The processed LARRY release (Figshare 20780344, version 1) provides
integer spliced/unspliced counts, sampling days 2/4/6, annotations, and clone
membership. The two small unipotent subsets are selected for this MVP; no raw
reads or full atlas will be processed. Synthetic `Centroid` rows must be excluded.
The original study is mouse in-vitro hematopoiesis (Weinreb et al., Science 2020,
10.1126/science.aaw3381). Some subsequent sources incorrectly call it human.

## Analysis plan (before inspecting velocity results)

1. Combine real cells from monocyte and neutrophil subsets, deduplicating barcodes.
   Preserve clone membership, counts, annotations and provenance. Audit integer
   counts, depths, time coverage and clone coverage; retain the authors' QC.
2. Estimate deterministic (steady-state, related to the original velocyto model)
   and stochastic scVelo velocities from counts, with 2,000 HVGs, shared-count
   threshold 20, 30 PCs and 30 neighbors. Labels, days and clones are not fitting
   inputs. Repeat with 15 and 50 neighbors as sensitivity, not optimization.
3. Compare clone/time-mean velocity with later-minus-earlier clone-mean normalized
   spliced expression in the same gene coordinates. Primary target uses unsmoothed
   counts; smoothed counts are secondary. Use adjacent observed days, a reversed
   velocity control, and future clone permutations within time and fate cohort.
   Aggregate and bootstrap by clone, not by cell. This is a finite 48-hour change,
   not an instantaneous velocity truth or a tracked individual cell.
4. Build a minimal CellRank-inspired Markov chain: 80% velocity-aligned neighbor
   transitions + 20% expression-neighbor diffusion. Compare diffusion-only and
   reversed-velocity chains. Infer absorption probabilities by sparse linear
   solves. Terminal sets: annotated day-6 monocytes/neutrophils from training
   clones only. Split clones 60/40 within cohort, seed 20261203. Evaluate day-2
   undifferentiated cells in held-out clones against observed day-6 clonal fate.
   This is transductive: all expression profiles enter the graph; test clone fate
   labels do not enter its kernel or terminal sets. No hyperparameter selection.
5. Report absorption steps, entropy and candidate ambiguous cells. A high-entropy
   location is not proof of a biological branching point. These preselected pure
   clones cannot validate predictions for genuinely bifating clones.
6. Attempt a single global hours-per-step calibration on training clone mean
   step decreases over observed intervals; evaluate on held-out clones against a
   constant elapsed-time baseline. Include negative changes in fitting. Reject
   physical-time interpretation if calibration is nonpositive or fails validation.
   Compare the raw U/(S+U) fraction with day and absorption steps descriptively.

## Evidence contract and limits

Two CPU wall-clock hours maximum for processing; small prepared matrices only.
Save checksums, package versions, cell/clone manifests, parameters, tables and
figures. Biological units are clones within one experimental system; confidence
intervals describe clone variability, not generalization to donors or species.
Future-profile smoothing and shared source measurement can inflate alignment;
report raw targets, matched permutations and diffusion controls explicitly.
Pure-clone selection enriches separable fates; performance is not population
calibration at a true multilineage branch. No claim about V(D)J is possible here:
that checkpoint concerns B/T lymphocytes and requires paired receptor data.
No perturbation, causal, or universal cell-world-model claim is supported.

## Implementation binding

Custom local Python analysis of prepared matrices, not a FASTQ workflow.
scVelo 0.3.4, Scanpy, NumPy/SciPy; fixed seeds and bounded CPU threads.
Run `run_mvp.py --cache /absolute/cache --out /absolute/results` in the recorded
environment. Large inputs and fitted objects stay outside Git.
