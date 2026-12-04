"""Post-selection robustness diagnostic: recover frozen-module connectivity in clone bootstraps."""
import argparse
import json
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from branching_flow import SEED
from followup_hypotheses import clones, truth


def graph(z):
    """Use exactly the discovery top-five rule, including deterministic ties."""
    corr=np.nan_to_num(np.corrcoef(z.T),nan=0.);np.fill_diagonal(corr,0)
    nearest=np.argsort(corr,axis=1)[:,-5:]
    adj=np.zeros_like(corr,dtype=bool)
    np.put_along_axis(adj,nearest,np.take_along_axis(corr,nearest,axis=1)>=.3,axis=1)
    adj|=adj.T
    return adj


def main():
    """Rebuild training graphs in clone bootstraps without module reselection."""
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--cache',type=Path,required=True,help='Existing velocity checkpoint cache');p.add_argument('--out',type=Path,required=True,help='Existing subgraph results directory')
    args=p.parse_args();root=Path(__file__).parent
    a=ad.read_h5ad(args.cache/'fitted-mvp.h5ad');obs=pd.read_csv(root/'results/cell-predictions.csv');segments=pd.read_csv(root/'segment-results/segment-assignments.csv')
    assert np.array_equal(a.obs.cell.to_numpy(),obs.cell.to_numpy()) and np.array_equal(obs.cell,segments.cell)
    names=clones(obs,obs.index[obs.split=='train'].to_numpy());genes=list(a.var_names[a.var.velocity_genes]);x=a[:,genes].X.toarray()
    modules=json.loads((args.out/'frozen-modules.json').read_text());rng=np.random.default_rng(SEED);rows=[]
    for segment in sorted({m['segment'] for m in modules}):
        mask=((obs.day.to_numpy()==2)&(obs.state.to_numpy()=='Undifferentiated')) if segment=='day_2' else segments.expression_segment.to_numpy()==int(segment.split('_')[1])
        available=[c for c in names if np.any(mask&(obs.clone.to_numpy()==c))]
        z=np.array([x[mask&(obs.clone.to_numpy()==c)].mean(0) for c in available]);y=truth(available)
        subset=[m for m in modules if m['segment']==segment];success=np.zeros(len(subset),int)
        original=pd.read_csv(args.out/'training-graph-edges.csv').query('segment == @segment')
        expected={frozenset([r.gene_i,r.gene_j]) for _,r in original.iterrows()}
        fitted=graph(z)
        observed={frozenset([genes[i],genes[j]]) for i,j in zip(*np.where(np.triu(fitted,1)))}
        assert expected==observed,'Graph reconstruction differs from frozen discovery graph'
        for _ in range(300):
            ix=np.concatenate([rng.choice(np.where(y==j)[0],size=np.sum(y==j),replace=True) for j in [0,1]])
            adj=graph(z[ix])
            for i,m in enumerate(subset):
                gi=[genes.index(g) for g in m['genes']]
                n,_=connected_components(csr_matrix(adj[np.ix_(gi,gi)]),directed=False)
                success[i]+=n==1
        rows.extend([dict(module=m['module'],segment=segment,genes=len(m['genes']),bootstrap_connected_fraction=s/300,bootstraps=300,post_selection_diagnostic=True) for m,s in zip(subset,success)])
    pd.DataFrame(rows).to_csv(args.out/'topology-bootstrap.csv',index=False)
    print(pd.DataFrame(rows).to_string(index=False))

if __name__=='__main__':main()
