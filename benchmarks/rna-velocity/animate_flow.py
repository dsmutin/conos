"""Scientific animation from stored simulated trajectories; no new model fit."""
import argparse
from pathlib import Path
import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
import numpy as np
from scipy.special import logsumexp


def main():
    p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True);args=p.parse_args()
    s=np.load(args.cache/'flow-finite_width-simulation.npz')
    a=ad.read_h5ad(args.cache/'fitted-mvp.h5ad')
    z=(a.X.toarray()-s['pca_mean']) @ s['components'].T / s['scale']
    paths=s['paths'];mu=s['mean'][-1];cov=s['covariance'][-1]
    y=paths[-1,:,None,:]-mu
    score=-.5*np.einsum('nbi,bij,nbj->nb',y,np.linalg.inv(cov),y)
    score-=.5*np.linalg.slogdet(cov)[1]
    color=np.exp(score-logsumexp(score,axis=1,keepdims=True))[:,1]
    fig,ax=plt.subplots(figsize=(7,5.4),layout='constrained')
    ax.scatter(z[:,0],z[:,1],s=4,c='#cccccc',alpha=.3,label='Observed expression landscape')
    scatter=ax.scatter(paths[0,:,0],paths[0,:,1],c=color,cmap='coolwarm_r',vmin=0,vmax=1,s=17,alpha=.8)
    ax.set_xlim(-2.8,3.8);ax.set_ylim(-3,2.4)
    ax.set_xlabel('Expression PC1 (standardized)');ax.set_ylabel('Expression PC2 (standardized)')
    ax.legend(loc='upper right',fontsize=8)
    title=ax.set_title('')
    fig.colorbar(scatter,ax=ax,label='Endpoint affinity: monocyte (red) → neutrophil (blue)')
    fig.text(.5,.005,'Simulated particles, not tracked live cells. Tube model without RNA correction.',
             ha='center',fontsize=8)
    def update(i):
        scatter.set_offsets(paths[i,:,:2]);title.set_text(f'Gradual branching flow — culture day {2+i*.125:.2f}')
        return scatter,title
    animation=FuncAnimation(fig,update,frames=len(paths),interval=150,blit=False)
    animation.save(args.out/'gradual-branching.gif',writer=PillowWriter(fps=7),dpi=110)
    plt.close(fig)


if __name__=='__main__':main()
