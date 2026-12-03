"""Bounded, transductive validation on prepared LARRY count matrices."""
import argparse
import hashlib
import importlib.metadata as metadata
import json
import time
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scvelo as scv
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score, brier_score_loss

SEED = 20261203
CHECKSUMS = {'mono': '01f4e084c37482e26800ba4dfa0202bd',
             'neu': '3192e2fe89d64f5d0d158c0e7d26c79d'}


def dense(x):
    return x.toarray() if sparse.issparse(x) else np.asarray(x)


def cosine(a, b):
    return np.sum(a * b, axis=-1) / np.maximum(
        np.linalg.norm(a, axis=-1) * np.linalg.norm(b, axis=-1), 1e-12)


def interval_table(obs, s, v):
    rows = []
    for clone, g in obs.groupby('clone', observed=True):
        days = sorted(g.day.unique())
        # Adjacent observed sampling days, with an explicit interval column.
        for d0, d1 in zip(days[:-1], days[1:]):
            i = g.index[g.day == d0].to_numpy()
            j = g.index[g.day == d1].to_numpy()
            a, b = s[i].mean(0), s[j].mean(0)
            vel = v[i].mean(0)
            rows.append(dict(clone=clone, cohort=g.cohort.iloc[0], day0=d0,
                             day1=d1, n0=len(i), n1=len(j),
                             alignment=float(cosine(vel, b-a)),
                             source=i, target=j, source_mean=a,
                             future_mean=b, velocity_mean=vel))
    return rows


def clone_ci(table, column, seed=SEED):
    values = table.groupby('clone')[column].mean().to_numpy()
    rng = np.random.default_rng(seed)
    means = np.mean(rng.choice(values, (2000, len(values)), replace=True), axis=1)
    return dict(mean=float(values.mean()), ci_low=float(np.quantile(means, .025)),
                ci_high=float(np.quantile(means, .975)), n_clones=len(values))


def validate_direction(obs, s, v, model, target_type, out):
    rows = interval_table(obs, s, v)
    rng = np.random.default_rng(SEED)
    null = []
    # Match sampling interval and fate-selected cohort, preserving global maturation.
    groups = {}
    for k, r in enumerate(rows):
        groups.setdefault((r['cohort'], r['day0'], r['day1']), []).append(k)
    for _ in range(200):
        values = np.zeros(len(rows))
        for indices in groups.values():
            # Random cyclic shift avoids pairing a clone with itself.
            order = rng.permutation(indices)
            shift = rng.integers(1, len(order)) if len(order) > 1 else 0
            for i, j in zip(order, np.roll(order, shift)):
                values[i] = cosine(rows[i]['velocity_mean'],
                                   rows[j]['future_mean']-rows[i]['source_mean'])
        tab = pd.DataFrame({'clone': [r['clone'] for r in rows], 'score': values})
        null.append(tab.groupby('clone').score.mean().mean())
    tab = pd.DataFrame([{k: r[k] for k in
        ['clone', 'cohort', 'day0', 'day1', 'n0', 'n1', 'alignment']} for r in rows])
    tab['model'], tab['target'] = model, target_type
    tab.to_csv(out / f'direction-{model}-{target_type}.csv', index=False)
    result = dict(model=model, target=target_type, **clone_ci(tab, 'alignment'),
                  fraction_positive=float((tab.groupby('clone').alignment.mean()>0).mean()),
                  reversed_mean=-float(tab.groupby('clone').alignment.mean().mean()),
                  matched_null_mean=float(np.mean(null)),
                  matched_null_low=float(np.quantile(null, .025)),
                  matched_null_high=float(np.quantile(null, .975)),
                  matched_null_p=float((1+np.sum(np.array(null)>=tab.groupby('clone').alignment.mean().mean()))/201))
    return result


def transitions(a, sign=1, diffusion=False):
    w = a.obsp['connectivities'].tocsr().astype(float)
    w.setdiag(0); w.eliminate_zeros()
    w = sparse.diags(1 / np.maximum(np.asarray(w.sum(1)).ravel(), 1e-15)) @ w
    if diffusion:
        return w.tocsr()
    mask = a.var.velocity_genes.to_numpy().astype(bool)
    s, v = dense(a.layers['Ms'])[:, mask], sign*dense(a.layers['velocity'])[:, mask]
    coo = w.tocoo()
    score = np.empty(len(coo.data))
    for start in range(0, len(score), 10000):
        sl = slice(start, start+10000)
        score[sl] = cosine(v[coo.row[sl]], s[coo.col[sl]]-s[coo.row[sl]])
    # A stable softmax with fixed temperature; diffusion restricts the manifold.
    z = sparse.csr_matrix((np.exp(np.clip(score/.1, -30, 30)),
                          (coo.row, coo.col)), shape=w.shape)
    z = sparse.diags(1/np.maximum(np.asarray(z.sum(1)).ravel(), 1e-15)) @ z
    return (.8*z + .2*w).tocsr()


def absorption(t, terminal):
    transient = np.where(terminal < 0)[0]
    absorbing = np.where(terminal >= 0)[0]
    q = t[transient][:, transient]
    r = np.column_stack([np.asarray(t[transient][:, absorbing[terminal[absorbing]==k]].sum(1)).ravel()
                         for k in range(2)])
    lu = splu((sparse.eye(len(transient))-q).tocsc())
    p = np.zeros((len(terminal), 2)); h = np.zeros(len(terminal))
    p[absorbing, terminal[absorbing]] = 1
    p[transient] = lu.solve(r); h[transient] = lu.solve(np.ones(len(transient)))
    conditional = np.full_like(p, np.nan)
    conditional[absorbing, terminal[absorbing]] = 0
    weighted_steps = lu.solve(p[transient])
    conditional[transient] = np.divide(weighted_steps, p[transient],
        out=np.full_like(weighted_steps, np.nan), where=p[transient]>1e-12)
    error = float(np.max(np.abs(p.sum(1)-1)))
    if error > 1e-6 or p.min() < -1e-7 or h.min() < -1e-7:
        raise ValueError(f'Invalid absorbing chain: probability error={error}')
    return np.clip(p, 0, 1), h, conditional, error


def world_model(a, obs, out, cache):
    rng = np.random.default_rng(SEED)
    train_clones = []
    for _, g in obs.groupby('cohort'):
        ids = np.array(sorted(g.clone.unique()))
        train_clones.extend(rng.permutation(ids)[:int(.6*len(ids))])
    obs['split'] = np.where(obs.clone.isin(train_clones), 'train', 'test')
    terminal = np.full(len(obs), -1)
    for k, label in enumerate(['Monocyte', 'Neutrophil']):
        terminal[(obs.state == label) & (obs.day == 6) & (obs.split == 'train')] = k
    obs['terminal_set'] = terminal
    results, calibration = [], []
    for name in ['velocity', 'diffusion', 'reversed']:
        t = transitions(a, sign=-1 if name == 'reversed' else 1,
                        diffusion=name == 'diffusion')
        if np.max(abs(np.asarray(t.sum(1)).ravel()-1))>1e-6:
            raise ValueError('Transition matrix is not row stochastic')
        sparse.save_npz(cache/f'transitions-{name}.npz',t)
        p, h, conditional, error = absorption(t, terminal)
        obs[f'p_neu_{name}'], obs[f'steps_{name}'] = p[:, 1], h
        obs[f'conditional_steps_mono_{name}'] = conditional[:,0]
        obs[f'conditional_steps_neu_{name}'] = conditional[:,1]
        obs[f'entropy_{name}'] = -np.sum(p*np.log2(np.maximum(p, 1e-15)), axis=1)
        early = obs[(obs.day == 2) & (obs.state == 'Undifferentiated') & (obs.split == 'test')]
        pred = early.groupby('clone')[f'p_neu_{name}'].mean()
        late = obs[obs.day == 6].groupby('clone').state.apply(lambda x: np.mean(x=='Neutrophil'))
        pred = pred[pred.index.isin(late.index)]
        truth = late.loc[pred.index].to_numpy()
        # These released unipotent cohorts have binary day-6 outcomes.
        if not np.all(np.isin(truth, [0, 1])):
            raise ValueError('Nonbinary fate requires fractional-outcome scoring')
        yhat = pred.to_numpy()
        brier = brier_score_loss(truth, yhat)
        auc = roc_auc_score(truth, yhat)
        boot = []
        for _ in range(2000):
            ix = rng.integers(len(truth), size=len(truth))
            if len(np.unique(truth[ix])) == 2:
                boot.append(roc_auc_score(truth[ix], yhat[ix]))
        results.append(dict(model=name, auc=float(auc), brier=float(brier),
                            auc_ci_low=float(np.quantile(boot,.025)), auc_ci_high=float(np.quantile(boot,.975)),
                            accuracy=float(np.mean((yhat>.5)==truth)), n_test_clones=len(truth),
                            probability_sum_error=error, n_terminal_mono=int(sum(terminal==0)),
                            n_terminal_neu=int(sum(terminal==1))))
        # Finite-step probabilities are explicitly probabilities per graph step.
        for steps in [1, 5, 20, 100]:
            f = np.eye(2)[np.maximum(terminal, 0)] * (terminal>=0)[:,None]
            for _ in range(steps):
                f = t @ f
                f[terminal>=0] = np.eye(2)[terminal[terminal>=0]]
            obs[f'hit_neu_{name}_{steps}'] = f[:,1]
            obs[f'hit_any_{name}_{steps}'] = f.sum(1)
        means = obs.groupby(['clone','split','day']).agg(h=(f'steps_{name}','mean')).reset_index()
        intervals = []
        for clone, g in means.groupby('clone'):
            g = g.sort_values('day')
            for i in range(len(g)):
                for j in range(i+1,len(g)):
                    x,y = g.iloc[i],g.iloc[j]
                    intervals.append(dict(clone=clone, split=x['split'], day0=x.day, day1=y.day,
                                          delta_h=x.h-y.h, elapsed=24*(y.day-x.day)))
        it = pd.DataFrame(intervals)
        tr,te = it[it.split=='train'],it[it.split=='test']
        scale = float(np.dot(tr.delta_h,tr.elapsed)/np.dot(tr.delta_h,tr.delta_h))
        it['predicted_hours'] = scale*it.delta_h
        it.to_csv(out/f'time-calibration-{name}.csv',index=False)
        calibration.append(dict(model=name, hours_per_step=scale,
             test_mae_hours=float(np.mean(abs(scale*te.delta_h-te.elapsed))),
             constant_baseline_mae_hours=float(np.mean(abs(np.median(tr.elapsed)-te.elapsed))),
             test_fraction_forward=float(np.mean(te.delta_h>0)),
             test_day_steps_spearman=float(spearmanr(
                 means[means.split=='test'].day,means[means.split=='test'].h).statistic)))
    pd.DataFrame(results).to_csv(out/'fate-metrics.csv',index=False)
    pd.DataFrame(calibration).to_csv(out/'clock-metrics.csv',index=False)
    obs.to_csv(out/'cell-predictions.csv',index=False)
    obs.groupby(['cohort','day']).agg(n=('clone','size'),
       raw_u_fraction=('raw_u_fraction','median'),entropy=('entropy_velocity','median'),
       steps=('steps_velocity','median')).to_csv(out/'maturation-summary.csv')
    return results, calibration


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args = parser.parse_args(); args.out.mkdir(parents=True,exist_ok=True)
    start = time.monotonic(); parts=[]; inventory=[]
    for cohort in ['mono','neu']:
        path=args.cache/f'{cohort}_unipotent_cells.h5ad'
        digest=hashlib.md5(path.read_bytes()).hexdigest()
        if digest != CHECKSUMS[cohort]: raise ValueError(f'Checksum failed: {path}')
        x=ad.read_h5ad(path); n_input=x.n_obs
        x=x[x.obs.state_info!='Centroid'].copy()
        clone=dense(x.obsm['X_clone'])
        if not np.all(clone.sum(1)==1): raise ValueError('Expected single clone per cell')
        obs=pd.DataFrame({'cell':x.obs_names,'clone':[f'{cohort}:{i}' for i in clone.argmax(1)],
             'cohort':cohort,'day':x.obs.time_info.to_numpy(),
             'state':x.obs.state_info.to_numpy(),'library':x.obs.Library.to_numpy(),
             'starting_population':x.obs['Starting population'].to_numpy()})
        layers={k:x.layers[k].astype(np.float32).tocsr() for k in ['spliced','unspliced']}
        for k,v in layers.items():
            if np.any(v.data<0) or not np.all(v.data==np.round(v.data)):
                raise ValueError(f'{k} is not nonnegative integer counts')
        s,u=[np.asarray(layers[k].sum(1)).ravel() for k in ['spliced','unspliced']]
        obs['raw_s_total'],obs['raw_u_total']=s,u
        obs['raw_u_fraction']=u/(u+s)
        obs['detected_spliced_genes']=np.asarray((layers['spliced']>0).sum(1)).ravel()
        var=pd.DataFrame(index=x.var_names)
        obj=ad.AnnData(X=layers['spliced'].copy(),obs=obs.set_index('cell',drop=False),var=var,layers=layers)
        obj.obsm['X_emb']=np.asarray(x.obsm['X_emb'])
        parts.append(obj)
        inventory.append(dict(cohort=cohort,path=str(path),md5=digest,input_rows=n_input,
                              real_cells=x.n_obs,genes=x.n_vars,clones=clone.shape[1]))
    if len(set(parts[0].obs_names)&set(parts[1].obs_names)):
        raise ValueError('Overlapping cohorts require explicit clone identity reconciliation')
    base=ad.concat(parts,join='inner',merge='same')
    obs=base.obs.reset_index(drop=True).copy()
    obs.to_csv(args.out/'input-manifest.csv',index=False)
    pd.DataFrame(inventory).to_csv(args.out/'input-inventory.csv',index=False)
    versions={k:metadata.version(k) for k in ['scvelo','scanpy','anndata','numpy','scipy','pandas','scikit-learn']}
    (args.out/'versions.json').write_text(json.dumps(versions,indent=2)+'\n')
    all_results=[]
    for k in [30,15,50]:
        a=base.copy()
        # scVelo 0.3.4 removed implicit HVG selection and log1p from this helper.
        scv.pp.filter_and_normalize(a,min_shared_counts=20)
        sc.pp.log1p(a)
        sc.pp.highly_variable_genes(a,n_top_genes=2000,flavor='seurat',subset=True)
        sc.pp.pca(a,n_comps=30,random_state=SEED)
        sc.pp.neighbors(a,n_neighbors=k,n_pcs=30,random_state=SEED)
        scv.pp.moments(a,n_pcs=None,n_neighbors=None)
        for mode in ['deterministic','stochastic']:
            scv.tl.velocity(a,mode=mode)
            mask=a.var.velocity_genes.to_numpy().astype(bool)
            v=dense(a.layers['velocity'])[:,mask]
            name=f'{mode}-k{k}'
            # Normalized, non-log spliced counts are retained in the layer.
            for target,s in [('raw',dense(a.layers['spliced'])[:,mask]),
                             ('smoothed',dense(a.layers['Ms'])[:,mask])]:
                r=validate_direction(obs,s,v,name,target,args.out)
                r['velocity_genes']=int(mask.sum());all_results.append(r)
                print(json.dumps(r),flush=True)
            if mode=='stochastic' and k==30:
                fate,clock=world_model(a,obs.copy(),args.out,args.cache)
                print('FATE',json.dumps(fate),flush=True)
                print('CLOCK',json.dumps(clock),flush=True)
                # Checkpoint stays outside Git; retain counts and fitted gene parameters.
                a.write_h5ad(args.cache/'fitted-mvp.h5ad',compression='gzip')
        if time.monotonic()-start>6000: raise TimeoutError('MVP compute budget reached')
    pd.DataFrame(all_results).to_csv(args.out/'direction-summary.csv',index=False)
    (args.out/'run.json').write_text(json.dumps(dict(seed=SEED,wall_seconds=time.monotonic()-start,
         n_cells=base.n_obs,versions=versions,parameters=dict(shared_counts=20,hvg=2000,pcs=30,
         neighbors=[30,15,50],velocity_weight=.8,temperature=.1)),indent=2)+'\n')
    plot(args.out,base.obsm['X_emb'])


def plot(out,xy):
    obs=pd.read_csv(out/'cell-predictions.csv');summary=pd.read_csv(out/'direction-summary.csv')
    fig,ax=plt.subplots(2,3,figsize=(15,9),layout='constrained')
    colors={'Undifferentiated':'#9d9d9d','Monocyte':'#cc6677','Neutrophil':'#4477aa',
            'Baso':'#ddcc77','Ccr7_DC':'#228833','Meg':'#aa3377'}
    for label,g in obs.groupby('state'):
        ix=g.index.to_numpy();ax[0,0].scatter(xy[ix,0],xy[ix,1],s=5,label=label,c=colors.get(label,'black'))
    ax[0,0].legend(markerscale=2,fontsize=8);ax[0,0].set_title('Author SPRING: real cells only')
    for axis,col,title in [(ax[0,1],'p_neu_velocity','P(neutrophil): velocity Markov chain'),
                           (ax[0,2],'entropy_velocity','Fate entropy (bits): ambiguity, not branch truth')]:
        im=axis.scatter(xy[:,0],xy[:,1],c=obs[col],s=5,cmap='viridis',vmin=0,vmax=1)
        fig.colorbar(im,ax=axis);axis.set_title(title,fontsize=10)
    sub=summary[(summary.target=='raw') & summary.model.str.endswith('k30')]
    x=np.arange(len(sub));ax[1,0].errorbar(x,sub['mean'],
       yerr=np.vstack([sub['mean']-sub.ci_low,sub.ci_high-sub['mean']]),fmt='o',label='true clone')
    ax[1,0].scatter(x+.1,sub.matched_null_mean,marker='x',label='matched clone permutation')
    ax[1,0].axhline(0,color='grey',lw=.8);ax[1,0].set_xticks(x,sub.model.str.replace('-k30',''))
    ax[1,0].set_ylabel('Cosine with later raw spliced change');ax[1,0].legend(fontsize=8)
    fm=pd.read_csv(out/'fate-metrics.csv');ax[1,1].bar(fm.model,fm.auc,color=['#4477aa','#bbbbbb','#cc6677'])
    ax[1,1].axhline(.5,color='grey',ls='--');ax[1,1].set_ylim(0,1);ax[1,1].set_ylabel('Held-out day-2 clone fate AUROC')
    for cohort,g in obs.groupby('cohort'):
        by=g.groupby('day').raw_u_fraction
        ax[1,2].plot(by.median().index,by.median(),'-o',label=cohort)
    ax[1,2].set_xlabel('Actual sampling day');ax[1,2].set_ylabel('Median raw U / (S + U)');ax[1,2].legend()
    for axis in ax[0]: axis.set_xticks([]);axis.set_yticks([])
    fig.savefig(out/'mvp-overview.png',dpi=180)
    fig.savefig(out/'mvp-overview.pdf')
    plt.close(fig)


if __name__=='__main__':
    main()
