"""Descriptive marker checks and paired uncertainty for the completed MVP."""
import argparse
import json
from pathlib import Path
import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
from scipy import sparse
from run_mvp import absorption


def validate_math(obs,out):
    t=sparse.csr_matrix([[.2,.6,.2],[0,1,0],[0,0,1.]])
    p,h,c,_=absorption(t,np.array([-1,0,1]))
    assert np.allclose(p[0],[.75,.25]) and np.isclose(h[0],1.25)
    assert np.allclose(c[0],[1.25,1.25]) and np.isnan(c[1,1])
    checks={'analytic_three_state_chain':dict(probabilities=[.75,.25],expected_steps=1.25,
              conditional_steps=[1.25,1.25],checked=True)}
    for model in ['velocity','diffusion','reversed']:
        prob=obs[f'p_neu_{model}'].to_numpy()
        assert np.all((prob>=0)&(prob<=1))
        h=obs[f'steps_{model}'].to_numpy()
        c0=obs[f'conditional_steps_mono_{model}'].to_numpy()
        c1=obs[f'conditional_steps_neu_{model}'].to_numpy()
        weighted=(1-prob)*np.nan_to_num(c0)+prob*np.nan_to_num(c1)
        error=float(np.max(abs(h-weighted)));assert error<1e-6
        hits=obs[[f'hit_any_{model}_{n}' for n in [1,5,20,100]]].to_numpy()
        assert np.all(np.diff(hits,axis=1)>=-1e-9)
        assert hits.min()>=-1e-9 and hits.max()<=1+1e-9
        checks[model]=dict(conditional_time_identity_max_error=error,
              finite_step_hitting_monotone=True,probabilities_bounded=True)
    assert obs.groupby('clone').split.nunique().max()==1
    assert set(obs[obs.terminal_set>=0].split)=={'train'} and len(obs)==2315
    checks['split']=dict(no_clone_overlap=True,terminal_cells_training_only=True,real_cells=len(obs))
    (out/'validation.json').write_text(json.dumps(checks,indent=2)+'\n')


def main():
    p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True);args=p.parse_args()
    obs=pd.read_csv(args.out/'cell-predictions.csv')
    validate_math(obs,args.out)
    late=obs[obs.day==6].groupby('clone').state.apply(lambda x:np.mean(x=='Neutrophil'))
    early=obs[(obs.day==2)&(obs.state=='Undifferentiated')&(obs.split=='test')]
    tab=early.groupby('clone').agg(p_velocity=('p_neu_velocity','mean'),
         p_diffusion=('p_neu_diffusion','mean'),p_reversed=('p_neu_reversed','mean'))
    tab=tab.loc[tab.index.intersection(late.index)]
    tab['observed_neutrophil_fraction']=late.loc[tab.index]
    tab.to_csv(args.out/'heldout-clone-predictions.csv')
    rng=np.random.default_rng(20261203);rows=[]
    for model in ['velocity','reversed']:
        values=[]; briers=[]
        for _ in range(5000):
            ix=rng.integers(len(tab),size=len(tab));g=tab.iloc[ix]
            y=g.observed_neutrophil_fraction
            if y.nunique()!=2:continue
            values.append(roc_auc_score(y,g[f'p_{model}'])-roc_auc_score(y,g.p_diffusion))
            briers.append(np.mean((g[f'p_{model}']-y)**2-(g.p_diffusion-y)**2))
        rows.append(dict(model=model,comparison='diffusion',
           delta_auc=float(roc_auc_score(tab.observed_neutrophil_fraction,tab[f'p_{model}'])-
                           roc_auc_score(tab.observed_neutrophil_fraction,tab.p_diffusion)),
           delta_auc_low=float(np.quantile(values,.025)),delta_auc_high=float(np.quantile(values,.975)),
           delta_brier=float(np.mean((tab[f'p_{model}']-tab.observed_neutrophil_fraction)**2-
                             (tab.p_diffusion-tab.observed_neutrophil_fraction)**2)),
           delta_brier_low=float(np.quantile(briers,.025)),delta_brier_high=float(np.quantile(briers,.975))))
    pd.DataFrame(rows).to_csv(args.out/'paired-fate-comparisons.csv',index=False)
    # Descriptive correlations: clone/day means, not cell-level inferential p-values.
    means=obs.groupby(['clone','cohort','day']).agg(u=('raw_u_fraction','mean'),
           steps=('steps_velocity','mean')).reset_index()
    correlations=[]
    for cohort,g in means.groupby('cohort'):
        correlations.append(dict(cohort=cohort,day_u_spearman=float(spearmanr(g.day,g.u).statistic),
                                steps_u_spearman=float(spearmanr(g.steps,g.u).statistic)))
    pd.DataFrame(correlations).to_csv(args.out/'maturation-correlations.csv',index=False)
    candidates=obs[(obs.state=='Undifferentiated')&(obs.entropy_velocity>=.9)].copy()
    candidates.to_csv(args.out/'ambiguous-progenitors.csv',index=False)
    candidate_summary=dict(n_ambiguous=len(candidates),n_undifferentiated=int(sum(obs.state=='Undifferentiated')),
        day_counts={str(k):int(v) for k,v in candidates.day.value_counts().items()},
        warning='Entropy indicates model ambiguity; pure-clone release cannot validate a true bifurcation.')
    (args.out/'ambiguity-summary.json').write_text(json.dumps(candidate_summary,indent=2)+'\n')
    a=ad.read_h5ad(args.cache/'fitted-mvp.h5ad')
    assert np.array_equal(a.obs.cell.to_numpy(),obs.cell.to_numpy())
    genes=[g for g in ['Cd34','Mpo','Ltf','S100a8','Csf1r','Irf8'] if g in a.var_names]
    fig,axes=plt.subplots(2,len(genes),figsize=(3.1*len(genes),6.2),layout='constrained')
    gene_rows=[]
    for col,gene in enumerate(genes):
        ix=a.var_names.get_loc(gene)
        s=a.layers['Ms'][:,ix];u=a.layers['Mu'][:,ix]
        axes[0,col].scatter(s,u,c=obs.day,cmap='viridis',s=3,vmin=2,vmax=6,alpha=.5)
        slope=float(a.var.loc[gene,'velocity_gamma']);limits=np.array([0,float(np.quantile(s,.99))])
        axes[0,col].plot(limits,slope*limits,'--',color='black',lw=1)
        axes[0,col].set_title(gene);axes[0,col].set_xlabel('Smoothed spliced');axes[0,col].set_ylabel('Smoothed unspliced')
        for cohort,color in [('mono','#cc6677'),('neu','#4477aa')]:
            means=[]
            for day in [2,4,6]:
                m=(obs.cohort==cohort)&(obs.day==day)
                means.append(float(s[m].mean()))
                gene_rows.append(dict(gene=gene,cohort=cohort,day=day,
                      mean_spliced=float(s[m].mean()),mean_unspliced=float(u[m].mean()),
                      mean_velocity=float(a.layers['velocity'][m,ix].mean()),gamma=slope))
            axes[1,col].plot([2,4,6],means,'-o',label=cohort,c=color)
        axes[1,col].set_xlabel('Actual sampling day');axes[1,col].set_ylabel('Mean normalized spliced')
    axes[1,0].legend();fig.suptitle('Descriptive markers: shared smoothing; not independent validation\nPhase-portrait colors: day 2 (purple), 4 (green), 6 (yellow); dashed: fitted equilibrium')
    fig.savefig(args.out/'marker-phase-portraits.png',dpi=150);fig.savefig(args.out/'marker-phase-portraits.pdf')
    pd.DataFrame(gene_rows).to_csv(args.out/'marker-trends.csv',index=False)
    print(pd.DataFrame(rows).to_string(index=False));print(pd.DataFrame(correlations).to_string(index=False));print(candidate_summary)


if __name__=='__main__':main()
