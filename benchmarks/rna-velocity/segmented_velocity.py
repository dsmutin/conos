"""Clone-level, state-adjusted differential velocity within frozen segments."""
import argparse
import json
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from branching_flow import TubeFlow, clone_weights, SEED
from followup_hypotheses import clones, source_means, truth


def residualize(c,v):
    """Remove a nuisance design by least-squares projection."""
    return v-c@np.linalg.lstsq(c,v,rcond=None)[0]


def effect(c,v,y):
    """Estimate adjusted cohort effects and studentized statistics."""
    yr=residualize(c,y);den=yr@yr
    if den<1e-10: raise ValueError('Fate is unidentified after state adjustment')
    beta=yr@v/den
    error=v-yr[:,None]*beta
    df=len(y)-np.linalg.matrix_rank(c)-1
    se=np.sqrt(np.sum(error**2,axis=0)/df/den)
    return beta,beta/np.maximum(se,1e-12)


def main():
    """Apply frozen segment gates before held-out differential testing."""
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,required=True,help='Existing fitted-velocity cache')
    p.add_argument('--out',type=Path,required=True,help='Small evidence output directory')
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True);root=Path(__file__).parent
    a=ad.read_h5ad(args.cache/'fitted-mvp.h5ad');obs=pd.read_csv(root/'results/cell-predictions.csv')
    assert np.array_equal(a.obs.cell.to_numpy(),obs.cell.to_numpy())
    outer=obs.index[obs.split=='train'].to_numpy();test=obs.index[obs.split=='test'].to_numpy()
    ns={'train':clones(obs,outer),'test':clones(obs,test)}
    assert len(ns['test'])==103 and len(ns['train'])==152
    logv=np.asarray(a.layers['velocity'],float)/(1+np.asarray(a.layers['Ms']))
    flow=TubeFlow(a.X.toarray().astype(float),logv,obs,outer,8,False)
    genes=np.where(a.var.velocity_genes.to_numpy())[0];vel=np.asarray(a.layers['velocity'])[:,genes]
    depth=np.column_stack([np.log1p(obs.raw_s_total),np.log1p(obs.raw_u_total),(obs.starting_population=='Lin-Kit+Sca1+').astype(float),obs.day])
    km=KMeans(n_clusters=4,n_init=20,random_state=SEED).fit(flow.z[outer],sample_weight=clone_weights(obs,outer))
    segment=km.predict(flow.z)
    assignments=obs[['cell','clone','day','state','split']].copy();assignments['expression_segment']=segment
    assignments.to_csv(args.out/'segment-assignments.csv',index=False)
    # Shared whole-clone permutations retain repeated-clone dependence across segments.
    baseline=source_means(obs,flow.z,ns['test'])
    strata=KMeans(n_clusters=4,n_init=10,random_state=SEED).fit_predict(baseline)
    yall=truth(ns['test']);rng=np.random.default_rng(SEED);permuted=np.tile(yall,(2000,1))
    for i in range(2000):
        for s in np.unique(strata):
            ix=np.where(strata==s)[0];permuted[i,ix]=rng.permutation(yall[ix])
    definitions=[(f'day_{d}',(obs.day.to_numpy()==d)&((obs.state.to_numpy()=='Undifferentiated') if d==2 else True),False) for d in [2,4,6]]
    definitions += [(f'expression_{s}',segment==s,True) for s in range(4)]
    counts=[];selection=[];payload=[];coverage=[]
    for name,mask,with_day in definitions:
        data={}
        for split,names in ns.items():
            available=[c for c in names if np.any(mask&(obs.clone.to_numpy()==c))]
            rows=[np.where(mask&(obs.clone.to_numpy()==c))[0] for c in available]
            z=np.array([flow.z[ix].mean(0) for ix in rows])
            cov=np.array([depth[ix].mean(0) for ix in rows])[:,:4 if with_day else 3]
            values=np.array([vel[ix].mean(0) for ix in rows])
            x=np.column_stack([z,cov]);c=np.column_stack([np.ones(len(rows)),StandardScaler().fit_transform(x)])
            data[split]=dict(names=available,x=x,c=c,v=residualize(c,values),y=truth(available))
        tr,te=data['train'],data['test']
        ct={f'{s}_{f}':int(np.sum(data[s]['y']==f)) for s in ['train','test'] for f in [0,1]}
        record=dict(segment=name,**ct,test_clones=len(te['y']),status='ELIGIBLE')
        if min(ct['train_0'],ct['train_1'])<15 or min(ct['test_0'],ct['test_1'])<8:
            record['status']='INSUFFICIENT_DATA';counts.append(record);continue
        if min(len(tr['y'])-np.linalg.matrix_rank(tr['c'])-1,len(te['y'])-np.linalg.matrix_rank(te['c'])-1)<5:
            record['status']='INSUFFICIENT_DF';counts.append(record);continue
        scaler=StandardScaler().fit(tr['x'])
        propensity=LogisticRegression(C=1,max_iter=1000).fit(scaler.transform(tr['x']),tr['y']).predict_proba(scaler.transform(te['x']))[:,1]
        overlap=float(np.mean((propensity>=.1)&(propensity<=.9)))
        record['overlap_fraction']=overlap
        coverage.extend([dict(segment=name,clone=c,propensity=p) for c,p in zip(te['names'],propensity)])
        if overlap<.5:
            record['status']='INSUFFICIENT_OVERLAP';counts.append(record);continue
        beta,_=effect(tr['c'],tr['v'],tr['y']);chosen=np.argsort(abs(beta))[-20:][::-1]
        for j in chosen:selection.append(dict(segment=name,gene=a.var_names[genes[j]],training_coefficient=beta[j]))
        payload.append((name,tr,te,chosen,beta[chosen]));counts.append(record)
    pd.DataFrame(counts).to_csv(args.out/'segment-eligibility.csv',index=False)
    pd.DataFrame(coverage).to_csv(args.out/'state-overlap.csv',index=False)
    pd.DataFrame(selection).to_csv(args.out/'frozen-gene-selections.csv',index=False)
    results=[];nulls=[]
    for name,tr,te,chosen,train_beta in payload:
        beta,t=effect(te['c'],te['v'][:,chosen],te['y'])
        ix=np.array([ns['test'].index(c) for c in te['names']]);null=[]
        for yp in permuted[:,ix]:
            _,tp=effect(te['c'],te['v'][:,chosen],yp);null.append(tp)
        null=np.array(null);nulls.append(null)
        for j,g in enumerate(chosen):
            results.append(dict(segment=name,gene=a.var_names[genes[g]],training_coefficient=train_beta[j],heldout_coefficient=beta[j],t=t[j],permutation_p=(1+np.sum(abs(null[:,j])>=abs(t[j])))/2001,sign_replicates=np.sign(beta[j])==np.sign(train_beta[j])))
    result=pd.DataFrame(results)
    if len(result):
        pv=result.permutation_p.to_numpy();order=np.argsort(pv);q=np.empty(len(pv));q[order]=np.minimum.accumulate((pv[order]*len(pv)/np.arange(1,len(pv)+1))[::-1])[::-1]
        result['bh_q']=np.minimum(q,1)
        maximum=np.max(abs(np.concatenate(nulls,axis=1)),axis=1)
        result['max_t_p']=[(1+np.sum(maximum>=abs(t)))/2001 for t in result.t]
    result.to_csv(args.out/'differential-results.csv',index=False)
    record=dict(seed=SEED,test_clones=len(ns['test']),segments=len(definitions),eligible_segments=len(payload),tested_gene_segments=len(result),bh_discoveries=int((result.bh_q<.05).sum()) if len(result) else 0,max_t_discoveries=int((result.max_t_p<.05).sum()) if len(result) else 0,permutations=2000)
    (args.out/'run.json').write_text(json.dumps(record,indent=2)+'\n')
    print(pd.DataFrame(counts).to_string(index=False));print(json.dumps(record))
    if len(result):print(result.sort_values('permutation_p').head(12).to_string(index=False))

if __name__=='__main__': main()
