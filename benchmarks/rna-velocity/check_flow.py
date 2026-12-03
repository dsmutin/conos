"""Independent numerical checks for the gradual branching simulation."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from branching_flow import TubeFlow


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    flow=TubeFlow.__new__(TubeFlow);flow.dim=2;flow.weights=np.array([.5,.5])
    means=np.array([[0,0],[1,.5],[2,1.]])
    covariance=np.array([[[1,.2],[.2,.7]],[[.8,.1],[.1,1]],[[.6,0],[0,1.3]]])
    flow.mu=np.repeat(means[:,None,:],2,axis=1)
    flow.cov=np.repeat(covariance[:,None,:,:],2,axis=1)
    rng=np.random.default_rng(20261204)
    flow.z=rng.multivariate_normal(means[0],covariance[0],12000)
    _,snapshots,_=flow.simulate(np.arange(len(flow.z)),kappa=.2,alpha=0,
                               particles=1,dt=.03125)
    final=snapshots[6][:,0,:]
    mean_error=float(abs(final.mean(0)-means[-1]).max())
    covariance_error=float(abs(np.cov(final.T)-covariance[-1]).max())
    assert mean_error<.08 and covariance_error<.08
    result=dict(test='Known Gaussian mean/covariance propagation, two identical components',
        particles=len(final),dt_days=.03125,max_mean_error=mean_error,
        max_covariance_error=covariance_error,tolerance=.08,passed=True)
    (args.out/'gaussian-propagation-check.json').write_text(json.dumps(result,indent=2)+'\n')
    prediction=pd.read_csv(args.out/'heldout-predictions.csv').set_index('clone')
    assert len(prediction)==103 and not prediction.isna().any().any()
    assert prediction.to_numpy().min()>=0 and prediction.to_numpy().max()<=1
    manifest=pd.read_csv(args.out/'split-manifest.csv')
    assert manifest.groupby('clone').flow_split.nunique().max()==1
    train=set(manifest[manifest.flow_split!='test'].clone)
    assert not train.intersection(prediction.index)
    diagnostics=pd.read_csv(args.out/'branch-widths.csv')
    assert diagnostics.min_eigenvalue.min()>0
    assert diagnostics.covariance_equation_error.max()<1e-8
    print(json.dumps(result,indent=2));print('Prediction bounds, clone splits and covariance identities passed.')


if __name__=='__main__':main()
