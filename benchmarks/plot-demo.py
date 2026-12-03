"""Render exported Conos coordinates; no integration is recomputed in Python."""
import csv
import os
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
out = Path(os.environ.get('CONOS_OUTPUT', 'benchmarks/output'))
rows = list(csv.DictReader((out / 'demo-coordinates.csv').open()))
xy = np.array([[float(r['x']), float(r['y'])] for r in rows])
fig, axes = plt.subplots(1, 3, figsize=(18, 6), constrained_layout=True)
for ax, column, title in zip(axes, ['sample', 'cluster', 'label'],
        ['Sample', 'Leiden clusters', 'Author labels: BM1 only']):
    groups = sorted({r[column] for r in rows if r[column] not in ('NA', '')})
    colors = plt.get_cmap('tab20', max(1, len(groups)))
    for i, group in enumerate(groups):
        pick = np.array([r[column] == group for r in rows])
        ax.scatter(xy[pick, 0], xy[pick, 1], s=2, alpha=.7, color=colors(i), label=group, rasterized=True)
    ax.set(title=title, xlabel='Graph dimension 1', ylabel='Graph dimension 2')
    ax.set_aspect('equal', adjustable='datalim')
    ax.spines[['top', 'right']].set_visible(False)
    if column != 'cluster':
        ax.legend(loc='lower center', bbox_to_anchor=(.5, -.43 if column == 'label' else -.23),
                  ncol=2, fontsize=7, markerscale=3, frameon=False)
fig.savefig(out / 'conos-panel-demo.png', dpi=140, bbox_inches='tight')
