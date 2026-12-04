"""Validate segment/module evidence and render the scientific comparison figure."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root=Path(__file__).parent
seg=root/'segment-results';out=root/'subgraph-results'
elig=pd.read_csv(seg/'segment-eligibility.csv')
result=pd.read_csv(out/'heldout-module-results.csv')
modules=json.loads((out/'frozen-modules.json').read_text())
stability=pd.read_csv(out/'training-gene-stability.csv').set_index(['segment','gene'])
for m in modules:
    rows=stability.loc[[(m['segment'],g) for g in m['genes']]]
    assert rows.selected.all() and (rows.bootstrap_sign_agreement>=.9).all()
    assert (np.sign(rows.training_beta)==m['sign']).all()
for folder,file,qcol in [(seg,'differential-results.csv','bh_q'),(out,'heldout-module-results.csv','bh_q'),(out,'joint-normalized-results.csv','joint_bh_q')]:
    data=pd.read_csv(folder/file)
    expected=multipletests(data.permutation_p,method='fdr_bh')[1]
    assert np.allclose(expected,data[qcol],atol=1e-12)

edges=pd.read_csv(out/'training-graph-edges.csv')
assert len(modules)==len(result) and len({m['module'] for m in modules})==len(modules)
assert set(result.segment)<=set(elig.query("status == 'ELIGIBLE'").segment)
for m in modules:
    assert 3<=len(m['genes'])<=60
    chosen=edges[(edges.segment==m['segment'])&edges.gene_i.isin(m['genes'])&edges.gene_j.isin(m['genes'])]
    seen={m['genes'][0]}
    for _ in range(len(m['genes'])):
        for _,e in chosen.iterrows():
            if e.gene_i in seen or e.gene_j in seen:seen.update([e.gene_i,e.gene_j])
    assert seen==set(m['genes'])
if (out/'joint-normalized-results.csv').exists():
    joint=pd.read_csv(out/'joint-normalized-results.csv');scores=pd.read_csv(out/'joint-normalized-scores.csv')
    share=scores.query("endpoint == 'normalized_mass_share'").score
    assert share.between(0,1).all() and len(joint)==2*len(modules)
    original=result.set_index('module').heldout_effect
    repeated=joint.query("endpoint == 'signed_activity'").set_index('module').heldout_effect
    assert np.allclose(original.sort_index(),repeated.sort_index(),atol=1e-10)
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans'})
fig,axs=plt.subplots(1,3,figsize=(17,6.5),layout='constrained')
shown=elig.copy()
axs[0].barh(shown.segment,shown.overlap_fraction,color=['#67B88B' if s=='ELIGIBLE' else '#D785A6' for s in shown.status]);
for i,r in shown.iterrows():
    if pd.isna(r.overlap_fraction):axs[0].text(.03,i,'NA: insufficient cohort coverage',va='center',fontsize=8)
axs[0].invert_yaxis();axs[0].axvline(.5,ls='--',c='grey');axs[0].set_xlim(0,1);axs[0].set_xlabel('Test clones with propensity 0.1–0.9');axs[0].set_title('State overlap gates conditional tests')
for i,r in result.iterrows():
    axs[1].plot([r.effect_low,r.effect_high],[i,i],c='#67B88B');axs[1].scatter(r.heldout_effect,i,c='#407d60',s=18)
axs[1].set_yticks(range(len(result)),[m.replace('expression_2','state 2').replace('day_2','day 2').replace('_module_',' / ') for m in result.module],fontsize=8)
axs[1].invert_yaxis();axs[1].axvline(0,ls='--',c='grey');axs[1].set_xlabel('Held-out signed activity contrast; pointwise 95% CI');axs[1].set_title('16 frozen modules: no corrected discovery')
# Pick the largest module by training size alone, never by held-out p-value.
m=max(modules,key=lambda m:m['size']);genes=m['genes'];theta=np.linspace(0,2*np.pi,len(genes),endpoint=False);pos=np.column_stack([np.cos(theta),np.sin(theta)])
chosen=edges[(edges.segment==m['segment'])&edges.gene_i.isin(genes)&edges.gene_j.isin(genes)]
for _,e in chosen.iterrows():
    p,q=pos[genes.index(e.gene_i)],pos[genes.index(e.gene_j)]
    axs[2].plot([p[0],q[0]],[p[1],q[1]],c='#bbcbbf',lw=1+2*e.correlation)
axs[2].scatter(pos[:,0],pos[:,1],s=180,c='#D785A6',zorder=3)
for g,p in zip(genes,pos):axs[2].annotate(g,p*1.17,ha='center',va='center',fontsize=9)
axs[2].set_aspect('equal');axs[2].set_xlim(-1.6,1.6);axs[2].set_ylim(-1.6,1.6);axs[2].axis('off');axs[2].set_title('Largest single-fit component\n0% bootstrap connectivity recovery')
fig.savefig(out/'segment-subgraph-comparison.png',dpi=180);fig.savefig(out/'segment-subgraph-comparison.pdf')
print('PASS: eligibility, frozen module identity, connectivity, normalized bounds and equivalent conditional effects')
