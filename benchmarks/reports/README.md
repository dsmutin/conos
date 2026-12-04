# English scientific reports

- [Conos](conos.md): modern-R installation, graph mathematics, the five-hypothesis pilot and contemporary integration alternatives.
- [RNA velocity](rna-velocity.md): kinetic validation, Markov absorption, finite-width stochastic flows and four follow-up concepts, including negative controls and uncertainty.

These are local report manuscripts, not a claim that the unavailable `create-report`
skill ran. A separate CTLab `/new-report` publication workflow requires confirmation
of its outline and was not executed as part of this local edition. No new subagents
were used. The existing numerical evidence is linked from the manuscripts.

Render self-contained offline HTML with embedded scientific figures and native
MathML (no CDN or external fonts):

```sh
python -m pip install Markdown==3.10.1 latex2mathml==3.81.0
python benchmarks/reports/render.py --out /absolute/report-output
```

The observed renderer versions are pinned above; it does not change the R package
or scientific results. Generated HTML and screenshots stay outside Git because
figures/animations are embedded. This host's output directory is
`/mnt/tank/scratch/dsmutin/cache/conos-audit/reports/`.

The analysis sources, frozen selections, per-clone outcomes and small scientific
figures are tracked in the repository. Large matrices and particle ensembles are
kept in the external analysis cache.
