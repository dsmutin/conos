"""Finite-width, gradual branching diffusion on prepared LARRY expression states."""
import argparse
import json
import math
import time
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.spatial.distance import cdist
from scipy.stats import chi2
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import roc_auc_score, brier_score_loss, log_loss

SEED = 20261204


def metrics(y, p):
    p = np.clip(np.asarray(p), 1e-8, 1-1e-8)
    return dict(auc=float(roc_auc_score(y, p)), brier=float(brier_score_loss(y, p)),
                log_loss=float(log_loss(y, p)), accuracy=float(np.mean((p >= .5) == y)))


def early(obs, indices):
    return np.asarray(indices)[(obs.iloc[indices].day.to_numpy() == 2) &
        (obs.iloc[indices].state.to_numpy() == 'Undifferentiated')]


def aggregate(obs, indices, probabilities):
    d = pd.DataFrame({'clone': obs.iloc[indices].clone.to_numpy(), 'p': probabilities,
                      'y': (obs.iloc[indices].cohort.to_numpy() == 'neu').astype(int)})
    return d.groupby('clone').agg(p=('p', 'mean'), y=('y', 'first'))


def clone_weights(obs, indices):
    c = obs.iloc[indices].clone
    return 1 / c.map(c.value_counts()).to_numpy()


class TubeFlow:
    def __init__(self, x, velocity, obs, fit_indices, dim, isotropic):
        self.obs, self.indices, self.dim = obs, fit_indices, dim
        self.pca = PCA(n_components=dim, svd_solver='randomized', random_state=SEED)
        self.pca.fit(x[fit_indices])
        self.scale = np.sqrt(self.pca.explained_variance_)
        self.z = self.pca.transform(x) / self.scale
        self.v = velocity @ self.pca.components_.T / self.scale
        self.mu = np.zeros((3, 2, dim)); self.cov = np.zeros((3, 2, dim, dim))
        self.weights = np.array([obs.iloc[fit_indices].query('cohort == @cohort').clone.nunique()
                                for cohort in ['mono', 'neu']], dtype=float)
        self.weights /= self.weights.sum()
        for it, day in enumerate([2, 4, 6]):
            for b, cohort in enumerate(['mono', 'neu']):
                sub = obs.iloc[fit_indices]
                ix = np.asarray(fit_indices)[(sub.day == day) & (sub.cohort == cohort)]
                w = clone_weights(obs, ix); w /= w.sum()
                m = np.sum(self.z[ix]*w[:, None], axis=0)
                y = self.z[ix]-m
                cov = (y*w[:, None]).T @ y
                cov = .75*cov + .25*np.diag(np.diag(cov)) + .1*np.eye(dim)
                if isotropic: cov = np.eye(dim)*np.trace(cov)/dim
                self.mu[it, b], self.cov[it, b] = m, cov
        train_z = self.z[fit_indices]
        self.centers = KMeans(n_clusters=24, random_state=SEED, n_init=5).fit(train_z).cluster_centers_
        self.bandwidth = max(float(np.median(cdist(self.centers, self.centers)**2)), .1)
        self.rbf = Ridge(alpha=1).fit(self.features(train_z), self.v[fit_indices],
                                      sample_weight=clone_weights(obs, fit_indices))
        numerator, denominator = 0., 0.
        for _, group in obs.iloc[fit_indices].groupby('clone'):
            days = sorted(group.day.unique())
            for d0, d1 in zip(days[:-1], days[1:]):
                i = group.index[group.day == d0]; j = group.index[group.day == d1]
                dv = (self.z[j].mean(0)-self.z[i].mean(0))/(d1-d0)
                v = self.v[i].mean(0)
                numerator += float(v @ dv); denominator += float(v @ v)
        self.rna_scale = max(0., numerator/max(denominator, 1e-12))

    def features(self, z):
        return np.exp(-cdist(z, self.centers, 'sqeuclidean')/self.bandwidth)

    def parameters(self, t):
        k = 0 if t < 4 else 1
        u = np.clip((t-(2+2*k))/2, 0, 1)
        m = (1-u)*self.mu[k] + u*self.mu[k+1]
        c = (1-u)*self.cov[k] + u*self.cov[k+1]
        dm = (self.mu[k+1]-self.mu[k])/2
        dc = (self.cov[k+1]-self.cov[k])/2
        return m, c, dm, dc

    def responsibilities(self, z, t):
        m, c, _, _ = self.parameters(t)
        precision = np.linalg.inv(c)
        y = z[:, None, :]-m
        logits = -.5*np.einsum('nbi,bij,nbj->nb', y, precision, y)
        logits += np.log(self.weights) - .5*np.linalg.slogdet(c)[1]
        return np.exp(logits-logsumexp(logits, axis=1, keepdims=True))

    def simulate(self, indices, kappa, alpha, particles=256, dt=.125, seed=SEED,
                 reverse=False, keep_paths=False):
        rng = np.random.default_rng(seed)
        z = np.repeat(self.z[indices], particles, axis=0)
        snapshots = {2: z.reshape(len(indices), particles, self.dim).copy()}
        path_indices = rng.choice(len(z), min(160, len(z)), replace=False)
        paths = [z[path_indices].copy()]
        for step in range(round(4/dt)):
            t = 2+step*dt
            m, c, dm, dc = self.parameters(t)
            inv = np.linalg.inv(c)
            y = z[:, None, :]-m
            r = self.responsibilities(z, t)
            a = .5*dc @ inv-kappa*np.eye(self.dim)[None]
            b = dm[None]+np.einsum('bij,nbj->nbi', a, y)
            drift = np.einsum('nb,nbi->ni', r, b)
            if alpha:
                rv = self.rbf.predict(self.features(z))*self.rna_scale
                if reverse: rv = -rv
                drift = (1-alpha)*drift+alpha*rv
            diffusion = 2*kappa*np.einsum('nb,bij->nij', r, c)
            noise = np.einsum('nij,nj->ni', np.linalg.cholesky(diffusion), rng.normal(size=z.shape))
            z += dt*drift+np.sqrt(dt)*noise
            if not np.all(np.isfinite(z)) or np.max(np.linalg.norm(z, axis=1)) > 100:
                raise ValueError('Unstable simulation')
            if keep_paths: paths.append(z[path_indices].copy())
            if np.isclose(t+dt, 4) or np.isclose(t+dt, 6):
                snapshots[int(round(t+dt))] = z.reshape(len(indices), particles, self.dim).copy()
        p = self.responsibilities(z, 6)[:, 1].reshape(len(indices), particles).mean(1)
        return p, snapshots, np.asarray(paths)

    def diagnostics(self):
        rows = []
        for t in np.linspace(2, 6, 17):
            m, c, dm, dc = self.parameters(t)
            avg = c.mean(0); delta = m[0]-m[1]
            distance = .125*delta @ np.linalg.solve(avg, delta)
            distance += .5*(np.linalg.slogdet(avg)[1]-.5*np.linalg.slogdet(c)[1].sum())
            for b, name in enumerate(['mono', 'neu']):
                a = .5*dc[b] @ np.linalg.inv(c[b])-.2*np.eye(self.dim)
                residual = a @ c[b]+c[b] @ a.T+.4*c[b]-dc[b]
                rows.append(dict(day=t, branch=name, rms_radius=float(np.sqrt(np.trace(c[b]))),
                    volume95=float(np.pi**(self.dim/2)/math.gamma(self.dim/2+1)*
                        chi2.ppf(.95,self.dim)**(self.dim/2)*np.exp(.5*np.linalg.slogdet(c[b])[1])),
                    gaussian_overlap=float(np.exp(-distance)),
                    min_eigenvalue=float(np.linalg.eigvalsh(c[b]).min()),
                    covariance_equation_error=float(np.max(abs(residual)))))
        return pd.DataFrame(rows)


def future_scores(flow, obs, indices, snapshots, name):
    rng = np.random.default_rng(SEED)
    rows = []
    early_obs = obs.iloc[indices]
    for clone, g in early_obs.groupby('clone'):
        source = np.where(early_obs.clone.to_numpy() == clone)[0]
        initial = flow.z[indices[source]].mean(0)
        p0 = float(flow.responsibilities(flow.z[indices[source]], 2)[:,1].mean())
        for day in [4, 6]:
            target = obs.index[(obs.clone == clone) & (obs.day == day)].to_numpy()
            if not len(target): continue
            observed = flow.z[target]
            ensemble = snapshots[day][source].reshape(-1, flow.dim)
            ensemble = ensemble[rng.choice(len(ensemble), 256, replace=len(ensemble)<256)]
            m,c,_,_ = flow.parameters(day)
            b = (rng.random(256)<p0).astype(int)
            static = m[b]+np.einsum('nij,nj->ni',np.linalg.cholesky(c[b]),
                                    rng.normal(size=(256,flow.dim)))
            for predictor, sample in [(name,ensemble),('static_gaussian',static),
                                      ('persistence',np.repeat(initial[None],256,axis=0))]:
                energy = cdist(sample,observed).mean()-.5*np.linalg.norm(sample[:128]-sample[128:],axis=1).mean()
                rows.append(dict(model=predictor,clone=clone,day=day,
                    energy_score=float(energy),
                    centroid_mse=float(np.mean((sample.mean(0)-observed.mean(0))**2)),
                    dimension=flow.dim))
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--previous',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args = parser.parse_args(); args.out.mkdir(parents=True,exist_ok=True)
    started = time.monotonic()
    a = ad.read_h5ad(args.cache/'fitted-mvp.h5ad')
    obs = pd.read_csv(args.previous/'cell-predictions.csv')
    assert np.array_equal(a.obs.cell.to_numpy(),obs.cell.to_numpy())
    x = a.X.toarray().astype(float)
    velocity = np.asarray(a.layers['velocity'],dtype=float)/(1+np.asarray(a.layers['Ms']))
    outer = obs.index[obs.split=='train'].to_numpy()
    test = early(obs,obs.index[obs.split=='test'].to_numpy())
    rng = np.random.default_rng(SEED)
    inner_clones=[]
    for cohort in ['mono','neu']:
        ids = np.array(sorted(obs[(obs.split=='train') & (obs.cohort==cohort)].clone.unique()))
        inner_clones.extend(rng.permutation(ids)[:int(.75*len(ids))])
    inner = obs.index[(obs.split=='train') & obs.clone.isin(inner_clones)].to_numpy()
    valid = early(obs,obs.index[(obs.split=='train') & ~obs.clone.isin(inner_clones)].to_numpy())
    obs['flow_split'] = np.where(obs.split=='test','test',np.where(obs.clone.isin(inner_clones),'inner_train','validation'))
    obs[['cell','clone','day','state','flow_split']].to_csv(args.out/'split-manifest.csv',index=False)
    grid=[]; fitted={}
    for dim in [3,8]:
        for isotropic in [True,False]:
            flow=TubeFlow(x,velocity,obs,inner,dim,isotropic)
            fitted[dim,isotropic]=flow
            for kappa in [.05,.2]:
                for alpha in [0,.25,.5]:
                    p,_,_=flow.simulate(valid,kappa,alpha,particles=64,dt=.25)
                    tab=aggregate(obs,valid,p)
                    record=dict(dim=dim,isotropic=isotropic,kappa=kappa,alpha=alpha,
                                rna_scale=flow.rna_scale,**metrics(tab.y,tab.p))
                    grid.append(record);print('VALIDATION',json.dumps(record),flush=True)
    grid=pd.DataFrame(grid);grid.to_csv(args.out/'validation-grid.csv',index=False)
    selections={}
    for family, mask in [('isotropic',grid.isotropic & (grid.alpha==0)),
                         ('finite_width',~grid.isotropic & (grid.alpha==0)),
                         ('finite_width_rna',~grid.isotropic & (grid.alpha>0))]:
        row=grid[mask].sort_values('brier',kind='stable').iloc[0]
        selections[family]={k:row[k].item() if hasattr(row[k],'item') else row[k]
                            for k in ['dim','isotropic','kappa','alpha']}
    # Static Gaussian and logistic controls select dimension/regularization on validation only.
    controls=[]
    for dim in [3,8]:
        flow=fitted[dim,False]
        tab=aggregate(obs,valid,flow.responsibilities(flow.z[valid],2)[:,1])
        controls.append(dict(model='gaussian_day2',dim=dim,c=0.,**metrics(tab.y,tab.p)))
        ei=early(obs,inner)
        for c in [.1,1,10]:
            clf=LogisticRegression(C=c,max_iter=500).fit(flow.z[ei],
                (obs.iloc[ei].cohort=='neu').astype(int),sample_weight=clone_weights(obs,ei))
            tab=aggregate(obs,valid,clf.predict_proba(flow.z[valid])[:,1])
            controls.append(dict(model='logistic_day2',dim=dim,c=c,**metrics(tab.y,tab.p)))
    controls=pd.DataFrame(controls);controls.to_csv(args.out/'control-validation.csv',index=False)
    for name in ['gaussian_day2','logistic_day2']:
        row=controls[controls.model==name].sort_values('brier',kind='stable').iloc[0]
        selections[name]=dict(dim=int(row['dim']),c=float(row.c))
    # Persist all choices before evaluating any outer-test labels/scores.
    (args.out/'frozen-selections.json').write_text(json.dumps(selections,indent=2)+'\n')
    predictions={}; all_metrics=[]; future=[]; diagnostics=[]; final_flows={}; sensitivity=[]
    for family in ['isotropic','finite_width','finite_width_rna','reversed_rna']:
        config=selections['finite_width_rna' if family=='reversed_rna' else family]
        flow=TubeFlow(x,velocity,obs,outer,int(config['dim']),bool(config['isotropic']))
        final_flows[family]=flow
        p,snap,paths=flow.simulate(test,float(config['kappa']),float(config['alpha']),
                                   reverse=family=='reversed_rna',keep_paths=True)
        tab=aggregate(obs,test,p);predictions[family]=tab.p
        record=dict(model=family,**metrics(tab.y,tab.p));all_metrics.append(record)
        print('TEST',json.dumps(record),flush=True)
        diag=flow.diagnostics();diag['model']=family;diagnostics.append(diag)
        if family in ['finite_width','finite_width_rna']:
            future.append(future_scores(flow,obs,test,snap,family))
            np.savez_compressed(args.cache/f'flow-{family}-simulation.npz',paths=paths,
                    day4=snap[4],day6=snap[6],initial_indices=test,
                    mean=flow.mu,covariance=flow.cov,components=flow.pca.components_,
                    pca_mean=flow.pca.mean_,scale=flow.scale)
            # Numerical sensitivity is diagnostic only; it cannot change the chosen model.
            for dt,seed in [(.25,SEED),(.125,SEED+1),(.125,SEED+2)]:
                pp,_,_=flow.simulate(test,float(config['kappa']),float(config['alpha']),dt=dt,seed=seed)
                tt=aggregate(obs,test,pp)
                sensitivity.append(dict(model=family,dt=dt,seed=seed,
                    mean_abs_probability_change=float(abs(tt.p-tab.p).mean()),**metrics(tt.y,tt.p)))
    for name in ['gaussian_day2','logistic_day2']:
        config=selections[name];flow=TubeFlow(x,velocity,obs,outer,config['dim'],False)
        if name=='gaussian_day2': p=flow.responsibilities(flow.z[test],2)[:,1]
        else:
            ei=early(obs,outer)
            clf=LogisticRegression(C=config['c'],max_iter=500).fit(flow.z[ei],
                (obs.iloc[ei].cohort=='neu').astype(int),sample_weight=clone_weights(obs,ei))
            p=clf.predict_proba(flow.z[test])[:,1]
        tab=aggregate(obs,test,p);predictions[name]=tab.p
        all_metrics.append(dict(model=name,**metrics(tab.y,tab.p)))
    old=pd.read_csv(args.previous/'heldout-clone-predictions.csv').set_index('clone')
    for name,column in [('markov_expression','p_diffusion'),('markov_velocity','p_velocity')]:
        predictions[name]=old[column]
        all_metrics.append(dict(model=name,**metrics(old.observed_neutrophil_fraction,old[column])))
    pred=pd.DataFrame(predictions).sort_index()
    pred['observed_neutrophil_fraction']=old.loc[pred.index].observed_neutrophil_fraction
    assert len(pred)==103 and not pred.isna().any().any()
    pred.to_csv(args.out/'heldout-predictions.csv')
    result=pd.DataFrame(all_metrics);result.to_csv(args.out/'quality.csv',index=False)
    pd.concat(diagnostics).to_csv(args.out/'branch-widths.csv',index=False)
    pd.DataFrame(sensitivity).to_csv(args.out/'numerical-sensitivity.csv',index=False)
    fut=pd.concat(future)
    # Matched models share the same static/persistence references in a given PC space.
    fut=fut.drop_duplicates(['model','clone','day','dimension'])
    fut.to_csv(args.out/'future-state-scores.csv',index=False)
    fut.groupby(['model','dimension','day'])[['energy_score','centroid_mse']].mean().to_csv(args.out/'future-state-summary.csv')
    comparisons=[]; rng=np.random.default_rng(SEED)
    y=pred.observed_neutrophil_fraction.to_numpy()
    bootstrap=rng.integers(len(y),size=(2000,len(y)))
    for model,ref in [('finite_width','markov_expression'),('finite_width','isotropic'),
                      ('finite_width_rna','finite_width'),('finite_width','logistic_day2'),
                      ('finite_width_rna','reversed_rna')]:
        pm,pr=pred[model].to_numpy(),pred[ref].to_numpy()
        aucs=[];bs=[]
        for ix in bootstrap:
            if len(np.unique(y[ix]))<2:continue
            aucs.append(roc_auc_score(y[ix],pm[ix])-roc_auc_score(y[ix],pr[ix]))
            bs.append(np.mean((pm[ix]-y[ix])**2-(pr[ix]-y[ix])**2))
        comparisons.append(dict(model=model,reference=ref,
            delta_auc=roc_auc_score(y,pm)-roc_auc_score(y,pr),
            auc_low=float(np.quantile(aucs,.025)),auc_high=float(np.quantile(aucs,.975)),
            delta_brier=float(np.mean((pm-y)**2-(pr-y)**2)),
            brier_low=float(np.quantile(bs,.025)),brier_high=float(np.quantile(bs,.975))))
    pd.DataFrame(comparisons).to_csv(args.out/'paired-comparisons.csv',index=False)
    plot(args,obs,result,pred,final_flows['finite_width'])
    diag=pd.concat(diagnostics)
    assert diag.min_eigenvalue.min()>0 and diag.covariance_equation_error.max()<1e-8
    record=dict(seed=SEED,wall_seconds=time.monotonic()-started,test_clones=len(pred),
        outer_training_clones=obs.iloc[outer].clone.nunique(),
        inner_training_clones=len(inner_clones),validation_clones=obs.iloc[valid].clone.nunique(),
        min_covariance_eigenvalue=float(diag.min_eigenvalue.min()),
        max_covariance_equation_error=float(diag.covariance_equation_error.max()),
        transductive_velocity_checkpoint=True,supervision='training times and pure-clone fate cohorts')
    (args.out/'run.json').write_text(json.dumps(record,indent=2)+'\n')
    print('COMPLETED',json.dumps(record),flush=True)


def plot(args,obs,quality,pred,flow):
    saved=np.load(args.cache/'flow-finite_width-simulation.npz');paths=saved['paths']
    fig,ax=plt.subplots(2,2,figsize=(12,9),layout='constrained')
    labels=obs.state.to_numpy()
    for label,color in [('Undifferentiated','#aaaaaa'),('Monocyte','#cc6677'),('Neutrophil','#4477aa')]:
        ix=np.where(labels==label)[0];ax[0,0].scatter(flow.z[ix,0],flow.z[ix,1],s=4,c=color,label=label,alpha=.4)
    for j in range(paths.shape[1]):ax[0,0].plot(paths[:,j,0],paths[:,j,1],lw=.5,alpha=.25,color='#228833')
    ax[0,0].legend(fontsize=8);ax[0,0].set_title('Continuous particle flows; expression PC1 / PC2')
    for b,col in [(0,'#cc6677'),(1,'#4477aa')]:
        for t in [2,3,4,5,6]:
            m,c,_,_=flow.parameters(t)
            eig,vec=np.linalg.eigh(c[b,:2,:2]);ang=np.linspace(0,2*np.pi,100)
            ellipse=(vec @ (np.sqrt(chi2.ppf(.8,2)*eig)[:,None]*np.array([np.cos(ang),np.sin(ang)]))).T+m[b,:2]
            ax[0,1].plot(ellipse[:,0],ellipse[:,1],color=col,alpha=.6)
            ax[0,1].text(*m[b,:2],str(t),color=col,fontsize=9)
    ax[0,1].set_title('Branch cross-sections (80% projected ellipses), days 2–6')
    q=quality.sort_values('brier');ax[1,0].barh(q.model,q.brier,color='#4477aa')
    ax[1,0].set_xlabel('Held-out clone Brier error (lower is better)')
    for name in ['markov_expression','finite_width','finite_width_rna','logistic_day2']:
        bins=pd.cut(pred[name],np.linspace(0,1,6),include_lowest=True)
        g=pred.groupby(bins,observed=True).agg(p=(name,'mean'),y=('observed_neutrophil_fraction','mean'))
        ax[1,1].plot(g.p,g.y,'-o',label=name,ms=4)
    ax[1,1].plot([0,1],[0,1],'--',color='grey');ax[1,1].legend(fontsize=8)
    ax[1,1].set_xlabel('Predicted neutrophil probability');ax[1,1].set_ylabel('Observed fraction')
    fig.savefig(args.out/'flow-comparison.png',dpi=180);fig.savefig(args.out/'flow-comparison.pdf')


if __name__=='__main__':main()
