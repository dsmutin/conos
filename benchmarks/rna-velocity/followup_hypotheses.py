"""Frozen-split exploratory tests of four RNA-velocity follow-up concepts.
Run with the private analysis environment; see HYPOTHESIS_PLAN.md.
"""
import argparse
import hashlib
import json
import time
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.special import softmax
from sklearn.cluster import KMeans
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.preprocessing import StandardScaler
from branching_flow import TubeFlow, early, metrics, SEED
from run_mvp import CHECKSUMS

PROGRAMS = {
    'neutrophil_regulators': ['Gfi1','Cebpa','Cebpe'],
    'monocyte_regulators': ['Irf8','Klf4','Zeb2','Csf1r'],
    'neutrophil_effectors': ['Mpo','Elane','Ltf','S100a8','S100a9','Camp'],
    'monocyte_effectors': ['Lyz2','Ctss','Tyrobp','Lst1','Fcer1g'],
    'stem': ['Cd34','Kit','Hlf','Gata2'], 'cycle': ['Mki67','Top2a']}


def clones(obs, indices):
    return sorted(obs.iloc[early(obs, indices)].clone.unique())


def source_means(obs, values, names):
    return np.array([values[(obs.clone==c)&(obs.day==2)&(obs.state=='Undifferentiated')].mean(0) for c in names])


def tensor(obs, z, names):
    return np.array([[z[(obs.clone==c)&(obs.day==d)&((obs.state=='Undifferentiated') if d==2 else True)].mean(0) for d in [2,4,6]] for c in names])


def truth(names):
    return np.array([c.startswith('neu:') for c in names], int)


class Completion:
    """Low-rank clone/time conditioning from an observed initial fiber."""
    def __init__(self, t, rank, time_rank, ridge):
        self.mean=t.mean(0); centered=t-self.mean
        u,_,_=np.linalg.svd(centered.transpose(1,0,2).reshape(3,-1),full_matrices=False)
        q=u[:,:time_rank]
        projected=np.einsum('ntp,tk->nkp',centered,q)
        _,s,v=np.linalg.svd(projected.reshape(len(t),-1),full_matrices=False)
        patterns=v[:rank].reshape(rank,time_rank,8)*s[:rank,None,None]/np.sqrt(len(t)-1)
        self.w=np.einsum('rkp,tk->rtp',patterns,q)
        self.ridge=ridge
    def predict(self,x):
        w=self.w[:,0]
        factors=np.linalg.solve(w@w.T+self.ridge*np.eye(len(w)),w@(x-self.mean[0]).T).T
        return self.mean[None]+np.einsum('nr,rtp->ntp',factors,self.w)


class ConditionalRidge:
    """Matched full-rank regression from source to future clone means."""
    def __init__(self,t,ridge):
        self.model=Ridge(alpha=ridge).fit(t[:,0],t[:,1:].reshape(len(t),-1))
    def predict(self,x):
        return np.concatenate([x[:,None],self.model.predict(x).reshape(len(x),2,8)],axis=1)


def panel_weights(x,v,train_t,h,lam,reverse=False):
    distances=cdist(x,train_t[:,0],'sqeuclidean')
    logits=-distances/(2*h*h)
    if lam:
        delta=train_t[None,:,2]-x[:,None]
        cosine=np.einsum('ip,ijp->ij',v,delta)/np.maximum(np.linalg.norm(v,axis=1)[:,None]*np.linalg.norm(delta,axis=2),1e-12)
        if reverse: cosine=-cosine
        logits-=lam*np.maximum(0,-cosine)**2
    return softmax(logits,axis=1)


def score_samples(samples,observed):
    return float(cdist(samples,observed).mean()-.5*np.linalg.norm(samples[:128]-samples[128:],axis=1).mean())


def main():
    """Tune on frozen validation clones and evaluate all declared families."""
    p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,required=True,help='Existing prepared-data and fitted-velocity cache');p.add_argument('--out',type=Path,required=True,help='Directory for small evidence tables')
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True);start=time.monotonic()
    root=Path(__file__).parent
    a=ad.read_h5ad(args.cache/'fitted-mvp.h5ad');obs=pd.read_csv(root/'results/cell-predictions.csv')
    split=pd.read_csv(root/'flow-results/split-manifest.csv')
    assert np.array_equal(a.obs.cell.to_numpy(),obs.cell.to_numpy()) and np.array_equal(split.cell,obs.cell)
    obs['flow_split']=split.flow_split
    x=a.X.toarray().astype(float);velocity=np.asarray(a.layers['velocity'],float)/(1+np.asarray(a.layers['Ms']))
    indices={k:obs.index[obs.flow_split==k].to_numpy() for k in ['inner_train','validation','test']}
    indices['outer']=obs.index[obs.split=='train'].to_numpy()
    names={k:clones(obs,i) for k,i in indices.items()}
    assert len(names['test'])==103 and not set(names['test'])&set(names['outer'])
    # Compact programs use full-gene processed counts, never infer compartment labels.
    raw=[];inventory=[]
    for cohort in ['mono','neu']:
        path=args.cache/f'{cohort}_unipotent_cells.h5ad'
        assert hashlib.md5(path.read_bytes()).hexdigest()==CHECKSUMS[cohort],f'Unexpected input checksum: {path}'
        b=ad.read_h5ad(path)
        b=b[b.obs.state_info.astype(str)!='Centroid'].copy()
        feature=[]
        for layer in ['spliced','unspliced']:
            counts=b.layers[layer].tocsr(); totals=np.asarray(counts.sum(1)).ravel()
            for name,genes in PROGRAMS.items():
                present=[g for g in genes if g in b.var_names]
                assert len(present)==len(genes),f'Incomplete predefined program: {cohort}/{name}'
                inventory.append(dict(cohort=cohort,layer=layer,program=name,present=','.join(present),missing=','.join(set(genes)-set(present))))
                v=counts[:,b.var_names.get_indexer(present)].toarray()*1e4/np.maximum(totals[:,None],1)
                feature.append(np.log1p(v).mean(1))
        raw.append(pd.DataFrame(np.array(feature).T,index=b.obs_names))
    programs=pd.concat(raw).loc[obs.cell].to_numpy()
    pd.DataFrame(inventory).to_csv(args.out/'program-inventory.csv',index=False)
    validation=[];choices={};predictions={};future=[]
    for family,cols in [('program_spliced',6),('program_spliced_unspliced',12)]:
        xx={k:source_means(obs,programs[:,:cols],ns) for k,ns in names.items()}
        scaler=StandardScaler().fit(xx['inner_train'])
        for c in [.1,1,10]:
            model=LogisticRegression(C=c,max_iter=1000).fit(scaler.transform(xx['inner_train']),truth(names['inner_train']))
            pp=model.predict_proba(scaler.transform(xx['validation']))[:,1]
            validation.append(dict(family=family,c=c,**metrics(truth(names['validation']),pp)))
        best=min([r for r in validation if r['family']==family],key=lambda r:r['brier'])
        choices[family]={'c':best['c']}
        scaler=StandardScaler().fit(xx['outer'])
        model=LogisticRegression(C=best['c'],max_iter=1000).fit(scaler.transform(xx['outer']),truth(names['outer']))
        predictions[family]=model.predict_proba(scaler.transform(xx['test']))[:,1]
    # Training/validation coordinates are separate from final outer-training coordinates.
    flows={k:TubeFlow(x,velocity,obs,indices[k],8,False) for k in ['inner_train','outer']}
    tensors={k:tensor(obs,flows['inner_train'].z,names[k]) for k in ['inner_train','validation']}
    for family in ['tensor_completion','conditional_ridge']:
        configs=([dict(rank=r,time_rank=t,ridge=l) for r in [2,4,8] for t in [2,3] for l in [.1,1,10]] if family=='tensor_completion' else [dict(ridge=l) for l in [.1,1,10]])
        for config in configs:
            model=(Completion if family=='tensor_completion' else ConditionalRidge)(tensors['inner_train'],**config)
            pred=model.predict(tensors['validation'][:,0])
            validation.append(dict(family=family,**config,future_mse=float(np.mean((pred[:,1:]-tensors['validation'][:,1:])**2))))
        best=min([r for r in validation if r['family']==family],key=lambda r:r['future_mse'])
        choices[family]={k:best[k] for k in configs[0]}
    flow=flows['inner_train'];train_t=tensors['inner_train'];valid_t=tensors['validation']
    distances=cdist(train_t[:,0],train_t[:,0]);np.fill_diagonal(distances,np.inf)
    h0=float(np.median(np.sort(distances,axis=1)[:,4]))
    vv=source_means(obs,flow.v,names['validation'])
    for family,lams in [('panel_expression',[0]),('panel_rna',[1,4,8])]:
        for mult in [.25,.5,1,2]:
            for lam in lams:
                w=panel_weights(valid_t[:,0],vv,train_t,h0*mult,lam)
                validation.append(dict(family=family,h_multiplier=mult,lam=lam,**metrics(truth(names['validation']),w@truth(names['inner_train']))))
        best=min([r for r in validation if r['family']==family],key=lambda r:r['brier'])
        choices[family]={k:best[k] for k in ['h_multiplier','lam']}
    # Freeze all tuning before final scores.
    (args.out/'frozen-selections.json').write_text(json.dumps(choices,indent=2)+'\n')
    pd.DataFrame(validation).to_csv(args.out/'validation-grid.csv',index=False)
    flow=flows['outer'];train_t=tensor(obs,flow.z,names['outer']);test_t=tensor(obs,flow.z,names['test'])
    rng=np.random.default_rng(SEED)
    for family in ['tensor_completion','conditional_ridge']:
        model=(Completion if family=='tensor_completion' else ConditionalRidge)(train_t,**choices[family])
        train_pred=model.predict(train_t[:,0]);pred=model.predict(test_t[:,0])
        probs=[]
        for i,clone in enumerate(names['test']):
            end=None
            for j,day in enumerate([4,6],1):
                residual=train_t[:,j]-train_pred[:,j]
                within=np.mean([np.cov(flow.z[(obs.clone==c)&(obs.day==day)].T,bias=True) for c in names['outer']],axis=0)
                cov=np.cov(residual.T,bias=True)+within
                cov=.75*cov+.25*np.diag(np.diag(cov))+.05*np.eye(8)
                sample=rng.multivariate_normal(pred[i,j],cov,size=256)
                target=flow.z[(obs.clone==clone)&(obs.day==day)]
                future.append(dict(model=family,clone=clone,day=day,energy_score=score_samples(sample,target),centroid_mse=float(np.mean((pred[i,j]-target.mean(0))**2))))
                if day==6: end=sample
            probs.append(flow.responsibilities(end,6)[:,1].mean())
        predictions[family]=np.array(probs)
    distances=cdist(train_t[:,0],train_t[:,0]);np.fill_diagonal(distances,np.inf)
    h0=float(np.median(np.sort(distances,axis=1)[:,4]));vv=source_means(obs,flow.v,names['test'])
    for family in ['panel_expression','panel_rna','panel_reversed_rna']:
        config=choices['panel_rna' if family=='panel_reversed_rna' else family]
        w=panel_weights(test_t[:,0],vv,train_t,h0*config['h_multiplier'],config['lam'],family=='panel_reversed_rna')
        predictions[family]=w@truth(names['outer'])
        assert np.allclose(w.sum(1),1) and np.isfinite(w).all()
        for i,clone in enumerate(names['test']):
            for j,day in enumerate([4,6],1):
                selected=rng.choice(len(train_t),size=256,p=w[i]);sample=[]
                for c in selected:
                    pool=flow.z[(obs.clone==names['outer'][c])&(obs.day==day)]
                    sample.append(pool[rng.integers(len(pool))])
                sample=np.array(sample);target=flow.z[(obs.clone==clone)&(obs.day==day)]
                mean=w[i]@train_t[:,j]
                future.append(dict(model=family,clone=clone,day=day,energy_score=score_samples(sample,target),centroid_mse=float(np.mean((mean-target.mean(0))**2))))
    pred=pd.DataFrame(predictions,index=pd.Index(names['test'],name='clone'));pred['y']=truth(names['test'])
    old=pd.read_csv(root/'flow-results/heldout-predictions.csv',index_col=0)
    for name in ['finite_width','finite_width_rna','markov_expression','markov_velocity','logistic_day2']:
        pred[name]=old.loc[pred.index,name]
    assert not pred.isna().any().any()
    pred.to_csv(args.out/'heldout-predictions.csv')
    quality=pd.DataFrame([dict(model=k,**metrics(pred.y,pred[k])) for k in pred if k!='y'])
    quality.to_csv(args.out/'quality.csv',index=False)
    fut=pd.DataFrame(future);fut.to_csv(args.out/'future-scores.csv',index=False)
    previous=pd.read_csv(root/'flow-results/future-state-scores.csv')
    fut=pd.concat([fut,previous[previous.dimension==8]],ignore_index=True)
    fut.groupby(['model','day'])[['energy_score','centroid_mse']].mean().to_csv(args.out/'future-summary.csv')
    comparisons=[];boot=rng.integers(len(pred),size=(2000,len(pred)))
    for model,ref in [('program_spliced_unspliced','program_spliced'),('panel_expression','finite_width'),('panel_rna','panel_expression'),('panel_rna','panel_reversed_rna'),('tensor_completion','conditional_ridge')]:
        delta=(pred[model].to_numpy()-pred.y.to_numpy())**2-(pred[ref].to_numpy()-pred.y.to_numpy())**2
        values=delta[boot].mean(1)
        comparisons.append(dict(endpoint='brier',model=model,reference=ref,delta=delta.mean(),low=np.quantile(values,.025),high=np.quantile(values,.975)))
    for model,ref in [('tensor_completion','conditional_ridge'),('tensor_completion','static_gaussian'),('conditional_ridge','static_gaussian'),('conditional_ridge','finite_width'),('panel_expression','static_gaussian'),('panel_rna','panel_expression')]:
        for endpoint in ['energy_score','centroid_mse']:
            # Original baseline centroid uses sample mean; distinguish that Monte Carlo approximation in report.
            grouped=fut.groupby(['model','clone'])[endpoint].mean().unstack(0)
            delta=(grouped[model]-grouped[ref]).to_numpy();values=delta[boot].mean(1)
            comparisons.append(dict(endpoint=endpoint,model=model,reference=ref,delta=delta.mean(),low=np.quantile(values,.025),high=np.quantile(values,.975)))
    pd.DataFrame(comparisons).to_csv(args.out/'paired-comparisons.csv',index=False)
    differential(a,obs,flow,names,args.out)
    (args.out/'run.json').write_text(json.dumps(dict(seed=SEED,wall_seconds=time.monotonic()-start,source_clones={k:len(v) for k,v in names.items()},test_reused=True,compartment_test='NOT_ELIGIBLE'),indent=2)+'\n')
    print(quality.to_string(index=False));print(pd.read_csv(args.out/'future-summary.csv').to_string(index=False))


def differential(a,obs,flow,names,out):
    """Explore held-out fate-associated velocity after source-state adjustment."""
    genes=np.where(a.var.velocity_genes.to_numpy())[0]
    vel=np.asarray(a.layers['velocity'])[:,genes]
    def design(ns):
        z=source_means(obs,flow.z,ns)
        depth=np.column_stack([np.log1p(obs.raw_s_total),np.log1p(obs.raw_u_total),(obs.starting_population=='Lin-Kit+Sca1+').astype(float)])
        return np.column_stack([np.ones(len(ns)),StandardScaler().fit_transform(np.column_stack([z,source_means(obs,depth,ns)]))])
    def adjusted(ns,cols):
        c=design(ns);v=source_means(obs,vel[:,cols],ns);y=truth(ns).astype(float)
        vr=v-c@np.linalg.lstsq(c,v,rcond=None)[0];yr=y-c@np.linalg.lstsq(c,y,rcond=None)[0]
        beta=yr@vr/(yr@yr)
        return c,vr,beta
    _,_,beta=adjusted(names['outer'],np.arange(len(genes)))
    selected=np.argsort(abs(beta))[-20:][::-1]
    # Save training-selected genes before any held-out differential estimate.
    pd.DataFrame({'gene':a.var_names[genes[selected]],'training_coefficient':beta[selected]}).to_csv(out/'differential-selection.csv',index=False)
    c,v,held=adjusted(names['test'],selected);y=truth(names['test']).astype(float)
    z=source_means(obs,flow.z,names['test'])
    strata=KMeans(n_clusters=4,n_init=10,random_state=SEED).fit_predict(z)
    rng=np.random.default_rng(SEED);null=[]
    for _ in range(2000):
        yp=y.copy()
        for s in np.unique(strata):
            ix=np.where(strata==s)[0];yp[ix]=rng.permutation(y[ix])
        yr=yp-c@np.linalg.lstsq(c,yp,rcond=None)[0]
        null.append(yr@v/max(yr@yr,1e-12))
    null=np.array(null);pv=(1+(abs(null)>=abs(held)).sum(0))/2001
    order=np.argsort(pv);q=np.empty(20);q[order]=np.minimum.accumulate((pv[order]*20/np.arange(1,21))[::-1])[::-1];q=np.minimum(q,1)
    pd.DataFrame(dict(gene=a.var_names[genes[selected]],training_coefficient=beta[selected],heldout_coefficient=held,permutation_p=pv,bh_q=q,sign_replicates=np.sign(beta[selected])==np.sign(held))).to_csv(out/'differential-results.csv',index=False)
    pd.DataFrame(dict(clone=names['test'],stratum=strata,cohort=y)).to_csv(out/'differential-strata.csv',index=False)

if __name__=='__main__': main()
