# English scientific reports

- [Conos](conos.md): modern-R installation, graph mathematics, the five-hypothesis pilot and contemporary integration alternatives.
- [RNA velocity](rna-velocity.md): kinetic validation, Markov absorption, finite-width stochastic flows and five follow-up concepts, including negative controls and uncertainty.

These are local report manuscripts, not a claim that the unavailable `create-report`
skill ran. The CTLab `/new-report` outline and publication were approved on 4 December 2026.
`publish_bundle.py` assembles gated bundles using that skill’s template, palette,
manifest and trace. The skill’s validator, local inliner, publisher and thumbnail
refresh complete publication. External literature references are retained in a
local references download; scientific figures and MathML need no external runtime. No new subagents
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

Published with `/new-report`, group `other`, manifest `groups: []` (admin
`dsmutin` only):

- https://ctlab.itmo.ru/~dsmutin/reports/other/conos-modern-r-20261204/
- https://ctlab.itmo.ru/~dsmutin/reports/other/rna-velocity-models-20261204/

Both bundles passed the skill validator, inline-asset conversion and desktop/mobile
render checks. PDFs and evidence downloads are part of each bundle. Catalog
previews were refreshed. Anonymous requests redirect to the reports login gate.

The final PDF export uses the public report base URL for all evidence links and
the reports application's CTLab corner mark. It was checked with pypdf: 26/44
web links for Conos/RNA respectively, zero local-file links. A rendered references
page is separate from the optional references download.

A read-only local HTTP reproduction of the application's sandbox policy found
that PDF downloads are blocked without `allow-downloads`; both succeed with that
flag. No live application/security-policy change was made during this check.
The proposed manifest-download-aware patch is outside the Conos package and
requires separate user authorization before changing/restarting the reports app.
Direct PDF URLs can be opened from chat independently of the report document's
sandbox. The final authenticated in-app tab could not be inspected with the
available tools; local server-decoration/CSP tests are distinguished from that.
