"""Evidence checks and publication figures for the frozen follow-up experiment."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from followup_hypotheses import Completion, ConditionalRidge, panel_weights
from branching_flow import metrics, SEED

ROOT=Path(__file__).parent
OUT=ROOT/'hypothesis-results'
pred=pd.read_csv(OUT/'heldout-predictions.csv',index_col=0)
quality=pd.read_csv(OUT/'quality.csv').set_index('model')
for model,row in quality.iterrows():
    for key,value in metrics(pred.y,pred[model]).items():
        assert np.isclose(value,row[key],atol=1e-12)
assert len(pred)==103 and np.isfinite(pred.to_numpy()).all()
assert ((pred.drop(columns='y')>=0)&(pred.drop(columns='y')<=1)).all().all()
split=pd.read_csv(ROOT/'flow-results/split-manifest.csv')
assert split.groupby('clone').flow_split.nunique().max()==1
selection=pd.read_csv(OUT/'differential-selection.csv')
diff=pd.read_csv(OUT/'differential-results.csv')
assert list(selection.gene)==list(diff.gene) and (diff.bh_q>=diff.permutation_p).all()
# Numerical identities of latent conditioning and normalized empirical panels.
rng=np.random.default_rng(SEED);t=rng.normal(size=(30,3,8));x=t[:4,0]
for model in [Completion(t,2,3,.1),ConditionalRidge(t,10)]:
    assert model.predict(x).shape==(4,3,8) and np.isfinite(model.predict(x)).all()
w0=panel_weights(x,np.ones_like(x),t,1,0)
w1=panel_weights(x,np.ones_like(x),t,1,0,True)
assert np.allclose(w0,w1) and np.allclose(w0.sum(1),1)
# Add descriptive paired intervals against the pre-existing matched PC8 references.
fut=pd.read_csv(OUT/'future-scores.csv')
old=pd.read_csv(ROOT/'flow-results/future-state-scores.csv').query('dimension == 8')
fut=pd.concat([fut,old],ignore_index=True)
comparisons=pd.read_csv(OUT/'paired-comparisons.csv')
boot=rng.integers(103,size=(2000,103));extra=[]
for reference in ['static_gaussian','finite_width']:
    for endpoint in ['energy_score','centroid_mse']:
        grouped=fut.groupby(['model','clone'])[endpoint].mean().unstack(0)
        delta=(grouped.conditional_ridge-grouped[reference]).to_numpy();b=delta[boot].mean(1)
        extra.append(dict(endpoint=endpoint,model='conditional_ridge',reference=reference,delta=delta.mean(),low=np.quantile(b,.025),high=np.quantile(b,.975)))
comparisons=pd.concat([comparisons,pd.DataFrame(extra)]).drop_duplicates(['endpoint','model','reference'],keep='last')
comparisons.to_csv(OUT/'paired-comparisons.csv',index=False)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10})
fig,axs=plt.subplots(1,3,figsize=(16,5.5),layout='constrained')
order=['finite_width','finite_width_rna','conditional_ridge','logistic_day2','tensor_completion','panel_expression','panel_rna','program_spliced','program_spliced_unspliced','markov_expression','markov_velocity']
labels={'finite_width':'Finite-width flow','finite_width_rna':'Flow + RNA','conditional_ridge':'Conditional ridge','logistic_day2':'Day-2 logistic','tensor_completion':'Tensor completion','panel_expression':'Empirical state panel','panel_rna':'Panel + RNA veto','program_spliced':'Regulatory programs: S','program_spliced_unspliced':'Regulatory programs: S + U','markov_expression':'Expression Markov','markov_velocity':'RNA Markov'}
axs[0].barh([labels[k] for k in order],quality.loc[order].brier,color=['#67B88B' if k=='finite_width' else '#D785A6' if k=='conditional_ridge' else '#c6d6cc' for k in order]);axs[0].invert_yaxis();axs[0].set_xlabel('Clone Brier error; lower is better');axs[0].set_title('Fate probabilities: 103 test clones')
summary=fut.groupby(['model','day']).energy_score.mean().unstack()
for model,color in [('conditional_ridge','#D785A6'),('panel_expression','#67B88B'),('tensor_completion','#D8B85A'),('finite_width','#407d60'),('static_gaussian','#777777')]:
    axs[1].plot([4,6],summary.loc[model,[4,6]],'-o',label=labels.get(model,model.replace('_',' ')),color=color)
axs[1].set_xticks([4,6]);axs[1].set_xlabel('Culture day');axs[1].set_ylabel('Energy score; lower is better');axs[1].set_title('Future expression distribution');axs[1].legend(fontsize=8)
axs[2].scatter(diff.training_coefficient,diff.heldout_coefficient,c='#D785A6',s=30)
for _,r in diff.iterrows():
    if r.gene in ['Angpt1','Zeb2','Fut8','Ms4a3']:axs[2].annotate(r.gene,(r.training_coefficient,r.heldout_coefficient),fontsize=8)
axs[2].axhline(0,color='grey',lw=.8);axs[2].axvline(0,color='grey',lw=.8);axs[2].set_xlabel('Adjusted training coefficient');axs[2].set_ylabel('Adjusted test coefficient');axs[2].set_title('Differential velocity: no BH q < 0.05')
fig.savefig(OUT/'followup-comparison.png',dpi=180);fig.savefig(OUT/'followup-comparison.pdf')
print(json.dumps({'metric_recomputation':'PASS','clone_split':'PASS','probability_bounds':'PASS','latent_conditioning':'PASS','selected_gene_identity':'PASS','test_clones':len(pred),'sign_replicates':int(diff.sign_replicates.sum()),'significant_genes':int((diff.bh_q<.05).sum()),'min_q':diff.bh_q.min()},indent=2))
