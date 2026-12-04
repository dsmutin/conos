"""Post-primary diagnostic: joint tests of frozen module activity and velocity mass share."""
import argparse
import json
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler
from branching_flow import TubeFlow, SEED
from followup_hypotheses import clones, source_means, truth
from segmented_velocity import residualize, effect


def main():
    """Test fixed modules under two explicitly recorded normalizations."""
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--cache',type=Path,required=True,help='Existing analysis cache');p.add_argument('--out',type=Path,required=True,help='Existing subgraph result directory')
    args=p.parse_args();root=Path(__file__).parent
    modules=json.loads((args.out/'frozen-modules.json').read_text())
    a=ad.read_h5ad(args.cache/'fitted-mvp.h5ad');obs=pd.read_csv(root/'results/cell-predictions.csv')
    outer=obs.index[obs.split=='train'].to_numpy();test=obs.index[obs.split=='test'].to_numpy()
    ns={'train':clones(obs,outer),'test':clones(obs,test)}
    flow=TubeFlow(a.X.toarray().astype(float),np.asarray(a.layers['velocity'],float)/(1+np.asarray(a.layers['Ms'])),obs,outer,8,False)
    assignments=pd.read_csv(root/'segment-results/segment-assignments.csv')
    assert np.array_equal(assignments.cell,obs.cell)
    gi=np.where(a.var.velocity_genes.to_numpy())[0];gn=list(a.var_names[gi]);vel=np.asarray(a.layers['velocity'])[:,gi]
    depth=np.column_stack([np.log1p(obs.raw_s_total),np.log1p(obs.raw_u_total),(obs.starting_population=='Lin-Kit+Sca1+').astype(float),obs.day])
    strata=KMeans(n_clusters=4,n_init=10,random_state=SEED).fit_predict(source_means(obs,flow.z,ns['test']))
    yall=truth(ns['test']);rng=np.random.default_rng(SEED);permuted=np.tile(yall,(2000,1))
    for i in range(2000):
        for s in np.unique(strata):
            ix=np.where(strata==s)[0];permuted[i,ix]=rng.permutation(yall[ix])
    rows=[];nulls=[];scores=[]
    for segment in sorted({m['segment'] for m in modules}):
        day_based=segment.startswith('day_')
        mask=((obs.day.to_numpy()==int(segment.split('_')[1]))&(obs.state.to_numpy()=='Undifferentiated')) if day_based else assignments.expression_segment.to_numpy()==int(segment.split('_')[1])
        data={}
        for split,names in ns.items():
            names=[c for c in names if np.any(mask&(obs.clone.to_numpy()==c))]
            ix=[np.where(mask&(obs.clone.to_numpy()==c))[0] for c in names]
            xx=np.column_stack([np.array([flow.z[i].mean(0) for i in ix]),np.array([depth[i].mean(0) for i in ix])[:,:3 if day_based else 4]])
            data[split]=dict(names=names,x=xx,y=truth(names),v=np.array([vel[i].mean(0) for i in ix]))
        tr,te=data['train'],data['test'];scaler=StandardScaler().fit(tr['x'])
        ctr=np.column_stack([np.ones(len(tr['x'])),scaler.transform(tr['x'])]);cte=np.column_stack([np.ones(len(te['x'])),scaler.transform(te['x'])])
        theta=np.linalg.lstsq(ctr,tr['v'],rcond=None)[0];sd=np.maximum(np.std(residualize(ctr,tr['v']),axis=0),1e-8)
        r=(te['v']-cte@theta)/sd;y=te['y'];ix=np.array([ns['test'].index(c) for c in te['names']])
        bi=np.array([np.concatenate([rng.choice(np.where(y==j)[0],size=np.sum(y==j),replace=True) for j in [0,1]]) for _ in range(2000)])
        for m in [m for m in modules if m['segment']==segment]:
            ids=[gn.index(g) for g in m['genes']];positive=np.maximum(0,m['sign']*r);total=positive.sum(1)
            assert np.all(total>0)
            endpoints={'signed_activity':m['sign']*r[:,ids].mean(1),'normalized_mass_share':positive[:,ids].sum(1)/total}
            assert np.all((endpoints['normalized_mass_share']>=0)&(endpoints['normalized_mass_share']<=1))
            for endpoint,score in endpoints.items():
                v=residualize(cte,score[:,None]);beta,t=effect(cte,v,y);null=[];bs=[]
                for yp in permuted[:,ix]:
                    _,tp=effect(cte,v,yp);null.append(tp[0])
                null=np.array(null);nulls.append(null)
                for b in bi:
                    bb,_=effect(cte[b],residualize(cte[b],score[b,None]),y[b]);bs.append(bb[0])
                rows.append(dict(module=m['module'],segment=segment,endpoint=endpoint,size=m['size'],genes=','.join(m['genes']),heldout_effect=beta[0],effect_low=np.quantile(bs,.025),effect_high=np.quantile(bs,.975),t=t[0],permutation_p=(1+np.sum(abs(null)>=abs(t[0])))/2001))
                scores.extend([dict(module=m['module'],clone=c,cohort=yy,endpoint=endpoint,score=ss) for c,yy,ss in zip(te['names'],y,score)])
    result=pd.DataFrame(rows)
    if len(result):
        pv=result.permutation_p.to_numpy();order=np.argsort(pv);q=np.empty(len(pv));q[order]=np.minimum.accumulate((pv[order]*len(pv)/np.arange(1,len(pv)+1))[::-1])[::-1]
        result['joint_bh_q']=np.minimum(q,1);mx=np.max(abs(np.array(nulls)),axis=0)
        result['joint_max_t_p']=[(1+np.sum(mx>=abs(t)))/2001 for t in result.t]
    result.to_csv(args.out/'joint-normalized-results.csv',index=False)
    pd.DataFrame(scores).to_csv(args.out/'joint-normalized-scores.csv',index=False)
    record=dict(modules=len(modules),tests=len(result),bh_discoveries=int((result.joint_bh_q<.05).sum()),max_t_discoveries=int((result.joint_max_t_p<.05).sum()),min_q=float(result.joint_bh_q.min()),secondary_endpoint_post_primary=True)
    (args.out/'normalization-check.json').write_text(json.dumps(record,indent=2)+'\n')
    print(result.sort_values('permutation_p').head(12).to_string(index=False));print(json.dumps(record))

if __name__=='__main__':main()
