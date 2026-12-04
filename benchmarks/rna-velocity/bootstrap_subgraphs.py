"""H5: freeze connected training gene modules and test normalized velocity activity."""
import argparse
import json
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler
from branching_flow import TubeFlow, SEED
from followup_hypotheses import clones, source_means, truth
from segmented_velocity import residualize, effect


def main():
    """Freeze connected training modules, then evaluate held-out activity."""
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,required=True,help='Existing prepared velocity cache')
    p.add_argument('--out',type=Path,required=True,help='Small evidence output directory')
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True);root=Path(__file__).parent
    a=ad.read_h5ad(args.cache/'fitted-mvp.h5ad');obs=pd.read_csv(root/'results/cell-predictions.csv')
    assert np.array_equal(a.obs.cell.to_numpy(),obs.cell.to_numpy())
    outer=obs.index[obs.split=='train'].to_numpy();test=obs.index[obs.split=='test'].to_numpy()
    ns={'train':clones(obs,outer),'test':clones(obs,test)}
    flow=TubeFlow(a.X.toarray().astype(float),np.asarray(a.layers['velocity'],float)/(1+np.asarray(a.layers['Ms'])),obs,outer,8,False)
    assignments=pd.read_csv(root/'segment-results/segment-assignments.csv')
    assert np.array_equal(assignments.cell,obs.cell)
    eligible=pd.read_csv(root/'segment-results/segment-eligibility.csv').query("status == 'ELIGIBLE'").segment.tolist()
    genes=np.where(a.var.velocity_genes.to_numpy())[0];gn=a.var_names[genes].to_numpy()
    vel=np.asarray(a.layers['velocity'])[:,genes];exp=a.X[:,genes].toarray()
    depth=np.column_stack([np.log1p(obs.raw_s_total),np.log1p(obs.raw_u_total),(obs.starting_population=='Lin-Kit+Sca1+').astype(float),obs.day])
    baseline=source_means(obs,flow.z,ns['test']);strata=KMeans(n_clusters=4,n_init=10,random_state=SEED).fit_predict(baseline)
    yall=truth(ns['test']);rng=np.random.default_rng(SEED);permuted=np.tile(yall,(2000,1))
    for i in range(2000):
        for s in np.unique(strata):
            ix=np.where(strata==s)[0];permuted[i,ix]=rng.permutation(yall[ix])
    modules=[];nodes=[];edges=[];payload=[];summary=[]
    for name in eligible:
        day_based=name.startswith('day_')
        mask=((obs.day.to_numpy()==int(name.split('_')[1]))&(obs.state.to_numpy()=='Undifferentiated')) if day_based else assignments.expression_segment.to_numpy()==int(name.split('_')[1])
        data={}
        for split,names in ns.items():
            names=[c for c in names if np.any(mask&(obs.clone.to_numpy()==c))]
            ix=[np.where(mask&(obs.clone.to_numpy()==c))[0] for c in names]
            xx=np.column_stack([np.array([flow.z[i].mean(0) for i in ix]),np.array([depth[i].mean(0) for i in ix])[:,:3 if day_based else 4]])
            c=np.column_stack([np.ones(len(ix)),StandardScaler().fit_transform(xx)])
            data[split]=dict(names=names,c=c,y=truth(names),v=np.array([vel[i].mean(0) for i in ix]),x=np.array([exp[i].mean(0) for i in ix]))
        tr,te=data['train'],data['test']
        sd=np.std(residualize(tr['c'],tr['v']),axis=0);sd=np.maximum(sd,1e-8)
        v=tr['v']/sd
        beta,_=effect(tr['c'],residualize(tr['c'],v),tr['y'])
        boots=[]
        for _ in range(300):
            bi=np.concatenate([rng.choice(np.where(tr['y']==j)[0],size=np.sum(tr['y']==j),replace=True) for j in [0,1]])
            b,_=effect(tr['c'][bi],residualize(tr['c'][bi],v[bi]),tr['y'][bi]);boots.append(b)
        boots=np.array(boots);agreement=np.mean(np.sign(boots)==np.sign(beta),axis=0)
        low,high=np.quantile(boots,[.1,.9],axis=0)
        selected=(agreement>=.9)&((low>0)|(high<0))
        corr=np.nan_to_num(np.corrcoef(tr['x'].T),nan=0.);np.fill_diagonal(corr,0)
        adj=np.zeros_like(corr,dtype=bool)
        for i in range(len(genes)):
            j=np.argsort(corr[i])[-5:];adj[i,j]=corr[i,j]>=.3
        adj|=adj.T
        for i,j in zip(*np.where(np.triu(adj,1))):edges.append(dict(segment=name,gene_i=gn[i],gene_j=gn[j],correlation=corr[i,j]))
        for i in range(len(genes)):nodes.append(dict(segment=name,gene=gn[i],training_beta=beta[i],bootstrap_sign_agreement=agreement[i],coefficient_low80=low[i],coefficient_high80=high[i],selected=bool(selected[i])))
        count=0
        for sign in [-1,1]:
            chosen=np.where(selected&(np.sign(beta)==sign))[0]
            if not len(chosen):continue
            _,labels=connected_components(csr_matrix(adj[np.ix_(chosen,chosen)]),directed=False)
            for label in np.unique(labels):
                ids=chosen[labels==label]
                if not 3<=len(ids)<=60:continue
                identifier=f'{name}_module_{count}';count+=1
                row=dict(module=identifier,segment=name,sign=sign,genes=gn[ids].tolist(),size=len(ids))
                modules.append(row);payload.append((row,tr,te,ids,sd))
        summary.append(dict(segment=name,graph_edges=int(adj.sum()/2),stable_genes=int(selected.sum()),candidate_modules=count,status='ELIGIBLE' if count else 'NOT_ELIGIBLE'))
    (args.out/'frozen-modules.json').write_text(json.dumps(modules,indent=2)+'\n')
    pd.DataFrame(nodes).to_csv(args.out/'training-gene-stability.csv',index=False)
    pd.DataFrame(edges).to_csv(args.out/'training-graph-edges.csv',index=False)
    pd.DataFrame(summary).to_csv(args.out/'discovery-summary.csv',index=False)
    rows=[];nulls=[];scores=[]
    for module,tr,te,ids,sd in payload:
        sign=module['sign'];c=te['c'];y=te['y'];score=sign*np.mean(te['v'][:,ids]/sd[ids],axis=1)
        v=residualize(c,score[:,None]);beta,t=effect(c,v,y)
        ix=np.array([ns['test'].index(clone) for clone in te['names']]);null=[]
        for yp in permuted[:,ix]:
            _,tp=effect(c,v,yp);null.append(tp[0])
        null=np.array(null);nulls.append(null)
        bs=[]
        for _ in range(2000):
            bi=np.concatenate([rng.choice(np.where(y==j)[0],size=np.sum(y==j),replace=True) for j in [0,1]])
            b,_=effect(c[bi],residualize(c[bi],score[bi,None]),y[bi]);bs.append(b[0])
        # Matched expression-only module control uses training residual expression SD.
        sx=np.maximum(np.std(residualize(tr['c'],tr['x'][:,ids]),axis=0),1e-8)
        expression=sign*np.mean(te['x'][:,ids]/sx,axis=1)
        eb,et=effect(c,residualize(c,expression[:,None]),y)
        rows.append(dict(module=module['module'],segment=module['segment'],genes=','.join(module['genes']),size=module['size'],heldout_effect=beta[0],effect_low=np.quantile(bs,.025),effect_high=np.quantile(bs,.975),t=t[0],permutation_p=(1+np.sum(abs(null)>=abs(t[0])))/2001,expression_effect=eb[0],expression_t=et[0]))
        scores.extend([dict(module=module['module'],clone=clone,cohort=yy,normalized_velocity_score=vv,expression_score=ee) for clone,yy,vv,ee in zip(te['names'],y,score,expression)])
    result=pd.DataFrame(rows)
    if len(result):
        pv=result.permutation_p.to_numpy();order=np.argsort(pv);q=np.empty(len(pv));q[order]=np.minimum.accumulate((pv[order]*len(pv)/np.arange(1,len(pv)+1))[::-1])[::-1]
        result['bh_q']=np.minimum(q,1);mx=np.max(abs(np.array(nulls)),axis=0)
        result['max_t_p']=[(1+np.sum(mx>=abs(t)))/2001 for t in result.t]
    result.to_csv(args.out/'heldout-module-results.csv',index=False)
    pd.DataFrame(scores).to_csv(args.out/'heldout-module-scores.csv',index=False)
    record=dict(seed=SEED,training_bootstraps=300,test_bootstraps=2000,test_permutations=2000,modules=len(result),bh_discoveries=int((result.bh_q<.05).sum()) if len(result) else 0,max_t_discoveries=int((result.max_t_p<.05).sum()) if len(result) else 0)
    (args.out/'run.json').write_text(json.dumps(record,indent=2)+'\n')
    print(pd.DataFrame(summary).to_string(index=False));print(result.to_string(index=False));print(json.dumps(record))

if __name__=='__main__':main()
