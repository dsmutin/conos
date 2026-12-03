"""Summarize repeated seeds; error bars are seed SD, not donor confidence intervals."""
import csv
import os
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out = Path(os.environ.get('CONOS_OUTPUT', 'benchmarks/output'))
summary = []
for stage in ('screen', 'validate'):
    rows = list(csv.DictReader((out / f'{stage}-metrics.csv').open()))
    arms = list(dict.fromkeys(r['arm'] for r in rows))
    for arm in arms:
        group = [r for r in rows if r['arm'] == arm]
        row = dict(stage=stage, arm=arm, repeats=len(group))
        for metric in ('macro_f1', 'ari', 'accuracy', 'coverage', 'cross_batch_weight', 'graph_seconds'):
            vals = [float(r[metric]) for r in group]
            row[f'{metric}_mean'] = np.mean(vals)
            row[f'{metric}_sd'] = np.std(vals, ddof=1)
        summary.append(row)
with (out / 'summary.csv').open('w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=list(summary[0]), lineterminator="\n")
    writer.writeheader(); writer.writerows(summary)
fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
for ax, stage in zip(axes, ('screen', 'validate')):
    group = [r for r in summary if r['stage'] == stage]
    y = np.arange(len(group))
    ax.barh(y, [r['macro_f1_mean'] for r in group],
            xerr=[r['macro_f1_sd'] for r in group], capsize=3,
            color=['#586174' if r['arm'] == 'baseline' else '#2a8799' for r in group])
    ax.set_yticks(y, [r['arm'] for r in group]); ax.invert_yaxis()
    ax.set(xlim=(.8, 1), xlabel='Macro-F1 (mean ± seed SD)',
           title='Tuning labels' if stage == 'screen' else 'Reserved BM1 labels')
    ax.spines[['top', 'right']].set_visible(False)
fig.savefig(out / 'quality-comparison.png', dpi=160)
for row in summary:
    print(row['stage'], row['arm'], f"F1={row['macro_f1_mean']:.5f}", f"ARI={row['ari_mean']:.5f}")
