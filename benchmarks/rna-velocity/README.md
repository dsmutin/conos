# RNA velocity validation and Markov MVP

For the subsequent continuous, finite-width branching diffusion and its quality
comparison, read [FLOW_REPORT.md](FLOW_REPORT.md).

Read [REPORT.md](REPORT.md) for the findings and [PLAN.md](PLAN.md) for the
pre-result design. All analyses use prepared matrices; no FASTQ/BAM processing.

The main analysis took about 80 seconds wall time with four CPU threads. Downloads,
installation, literature reading and supplemental inspection are separate. The
analysis is bounded to two small LARRY subsets (126.2 MB total download).

## Reproduce

Use Python 3.13 and the versions in `results/versions.json`. For example:

```sh
python -m venv --system-site-packages /absolute/cache/venv
/absolute/cache/venv/bin/python -m pip install scvelo==0.3.4
curl -fL https://ndownloader.figshare.com/files/37028572 \
  -o /absolute/cache/mono_unipotent_cells.h5ad
curl -fL https://ndownloader.figshare.com/files/37028575 \
  -o /absolute/cache/neu_unipotent_cells.h5ad
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 NUMBA_NUM_THREADS=4 \
  timeout 7200 /absolute/cache/venv/bin/python run_mvp.py \
  --cache /absolute/cache --out /absolute/results
OPENBLAS_NUM_THREADS=4 /absolute/cache/venv/bin/python inspect_results.py \
  --cache /absolute/cache --out /absolute/results
```

The script checks the publisher's MD5 checksums before reading. Choose a writable
`MPLCONFIGDIR` if needed. scVelo 0.3.4 no longer performs implicit log transformation
and HVG selection in `filter_and_normalize`; these steps are explicit in the script.
Normalization acts separately on spliced and unspliced layers, which remain linear;
only `X` is log transformed for expression PCA and neighbor construction.

On this host the private environment and large artifacts are under
`/mnt/tank/scratch/dsmutin/cache/rna-velocity-validation/`:

- `fitted-mvp.h5ad`: fitted count/moment/velocity object;
- `transitions-{velocity,diffusion,reversed}.npz`: sparse neighbor transition matrices;
- inputs, installation/download logs and execution logs.

The NPZ matrices describe pre-absorption transitions. `terminal_set` in
`results/cell-predictions.csv` identifies the boundary condition: -1 transient,
0 monocyte terminal, 1 neutrophil terminal. For absorbing-chain propagation, replace
terminal rows with identity rows. Cell order is the CSV row order. The CSV includes
fate probabilities, expected steps to any terminal, expected steps conditional on
each fate, and finite-step hitting probabilities. These steps are not hours.

`inspect_remote_h5.py` is an optional bounded HTTP-range metadata inspector. The
attempt to inspect the paired fetal BCR object failed on a remote range timeout;
it is not needed for the completed LARRY analysis. Do not interpret that failure
as evidence that the object lacks splicing layers.

Results are transductive and conditional on pure-clone cohort selection. They do
not establish unbiased probabilities at a real multilineage branching point.

## Four follow-up concepts and combined English reports

The full mathematical synthesis is in [the RNA velocity report](../reports/rna-velocity.md);
the separate [Conos report](../reports/conos.md) covers installation and integration.
Follow-up design: [HYPOTHESIS_PLAN.md](HYPOTHESIS_PLAN.md). `hypothesis-results/`
contains every selected model, validation grid, held-out clone prediction and
differential-velocity result. The eligible-source rule leaves 152 training and
103 test clones; the same prior outer test set is reused, so this is exploratory.

```sh
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 /absolute/cache/venv/bin/python \
  benchmarks/rna-velocity/followup_hypotheses.py \
  --cache /absolute/cache --out benchmarks/rna-velocity/hypothesis-results
OPENBLAS_NUM_THREADS=4 /absolute/cache/venv/bin/python \
  benchmarks/rna-velocity/inspect_followup.py
```

Run these from the repository root, after the existing MVP and flow runs.
The four new concepts take about 92 seconds with four CPU threads.
The positive new result is a simpler conditional-ridge future-state forecast;
adding RNA constraints does not improve the tested models. No significant
state-adjusted differential-velocity gene is established in the held-out clones.

## Segmented differential velocity and bootstrap-derived subgraphs

The approved segment extension is specified in [SEGMENT_PLAN.md](SEGMENT_PLAN.md).
The separate MetaFX-inspired hypothesis is [SUBGRAPH_PLAN.md](SUBGRAPH_PLAN.md).
Run after the existing flow/follow-up analyses, from the repository root:

```sh
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
python benchmarks/rna-velocity/segmented_velocity.py --cache "$RNA_CACHE" --out benchmarks/rna-velocity/segment-results
python benchmarks/rna-velocity/bootstrap_subgraphs.py --cache "$RNA_CACHE" --out benchmarks/rna-velocity/subgraph-results
python benchmarks/rna-velocity/normalized_flux_check.py --cache "$RNA_CACHE" --out benchmarks/rna-velocity/subgraph-results
python benchmarks/rna-velocity/check_subgraph_topology.py --cache "$RNA_CACHE" --out benchmarks/rna-velocity/subgraph-results
python benchmarks/rna-velocity/inspect_segments.py
```

Use the previously recorded Python environment and set `RNA_CACHE` to its existing
prepared-data directory. Two segments meet overlap gates. Forty gene–segment tests
and 16 extracted modules provide no corrected held-out discovery. The secondary
normalized-mass endpoint and topology robustness check are explicitly post-primary
exploratory diagnostics; they cannot retroactively validate discovery.
