"""Zero-new-observation baselines. Train on development menus and score separately."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import Chem,rdBase
from rdkit.Chem import rdFingerprintGenerator
from scipy.sparse import csr_matrix
from scipy.linalg import solve
from sklearn.ensemble import ExtraTreesRegressor
from threadpoolctl import threadpool_limits

import multicentre_lock as L
from randomized_contrast import calendar_data

SEED=20261214
TOL=1.e-7
RIDGE=.125
CANDIDATES=('kernel_edit','kernel_ring','kernel_mix','kernel_product','kernel_counts','trees','mean_three')


def digest(path):
    return hashlib.sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest()


def structural(f):
    # Neither label fields nor archived forecasts enter these transformations.
    g,t,h=L.matrices(f)
    product=rdFingerprintGenerator.GetMorganGenerator(radius=2,includeChirality=True,fpSize=2048)
    anchored=rdFingerprintGenerator.GetMorganGenerator(radius=6,includeChirality=True,
                    includeRedundantEnvironments=True,fpSize=512)
    vocabulary=('NH','ester','N5','substituted')
    local=[];products=[]
    for r in f.itertuples():
        parent=Chem.MolFromSmiles(r.parent_smiles)
        v=Chem.MolFromSmiles(r.variant_smiles)
        tokens,_=L.state(r)
        bits=anchored.GetFingerprintAsNumPy(parent,fromAtoms=[int(r.parent_n_idx)])
        local.append(np.r_[bits,[token==x for token in tokens for x in vocabulary]])
        products.append(product.GetFingerprintAsNumPy(v))
    bits=np.asarray(products,float)
    common=bits@bits.T
    count=bits.sum(1)
    tanimoto=common/(count[:,None]+count[None,:]-common)
    features=np.column_stack([local,h])
    return dict(kernel_edit=g,kernel_ring=t,kernel_mix=(g+t)*.5,
                kernel_product=tanimoto,kernel_counts=h@h.T/12.),features


def center(f):
    # Orthogonal projection onto all within-menu contrasts.
    ids,unique=pd.factorize(f.group_id)
    n=len(f)
    means=csr_matrix((1./np.sqrt(np.bincount(ids)[ids]),(ids,np.arange(n))),shape=(len(unique),n))
    return csr_matrix((np.ones(n),(np.arange(n),np.arange(n))),shape=(n,n))-means.T@means


def models(d,y,q):
    n=len(d)
    f=pd.concat([d,q],ignore_index=True)
    assert len(f)==2390 and f.pair_id.is_unique and not set(d.group_id)&set(q.group_id)
    kernels,X=structural(f[L.STRUCTURE])
    C=center(f)
    K={name:C@(C@k).T for name,k in kernels.items()}
    cy=C[:n,:n]@y
    split=[(f.index[(f.index<n)&(f.source!=s)],d.index[d.source==s]) for s in sorted(d.source.unique())]
    split.append((d.index,f.index[n:]))
    hat=pd.DataFrame(index=f.index,columns=CANDIDATES,dtype=float)
    for train,query in split:
        assert train.max()<n and not set(f.group_id[train])&set(f.group_id[query])
        for name,k in K.items():
            v=k[np.ix_(train,train)]
            v[np.diag_indices_from(v)]+=RIDGE
            w=solve(v,cy[train],assume_a='pos')
            hat.loc[query,name]=k[np.ix_(query,train)]@w
        tree=ExtraTreesRegressor(n_estimators=256,min_samples_leaf=2,max_features=1/3,
                                random_state=SEED,n_jobs=1)
        hat.loc[query,'trees']=tree.fit(X[train],cy[train]).predict(X[query])
    hat['mean_three']=hat[['kernel_edit','kernel_ring','trees']].mean(axis=1)
    assert np.isfinite(hat.values).all()
    hat=pd.DataFrame(C@hat.values,columns=hat.columns)
    assert np.max(abs(hat.groupby(f.group_id).mean().values))<1.e-10
    hat['uniform']=0.
    return hat.iloc[:n].copy(),hat.iloc[n:].reset_index(drop=True)


def losses(f,truth,score,fields):
    records=[]
    for ids in L.menus(f):
        obs=truth[ids]
        scores=score.values[ids]
        winners=np.abs(scores-scores.max(axis=0))<=TOL
        p=winners/winners.sum(axis=0)
        loss=(obs.max()-obs)@p
        hit=(obs.max()-obs<=TOL).astype(float)@p
        item=f.loc[ids[0],fields].to_list()
        records.extend([(*item,name,g,h) for name,g,h in zip(score.columns,loss,hit,strict=True)])
    return pd.DataFrame(records,columns=[*fields,'model','regret','hit'])


def write(out,name,df):
    df.to_csv(out/name,index=False,float_format='%.15g',lineterminator='\n')


def fit(out):
    out.mkdir(exist_ok=True,parents=True)
    d=L.bank_data().reset_index(drop=True)
    assert len(d)==2336 and d.group_id.nunique()==1094
    assert d.protocol_id.nunique()==55 and set(d.source)==set(L.base.SOURCES)
    # The paired file also includes other reports. Only development rows are used.
    labels=pd.read_csv(L.m.EDITS,usecols=['source','pair_id','variant_y'])
    labels=labels[labels.source.isin(L.base.SOURCES)].set_index('pair_id',verify_integrity=True)
    y=labels.loc[d.pair_id,'variant_y'].to_numpy()
    assert np.isfinite(y).all()
    q=calendar_data()
    assert not set(q.source)&set(d.source) and len(q)==54 and q.group_id.nunique()==24
    audit={'development_vs_outside':L.separation(d,q),
           'townsend_vs_kelly':L.separation(*[g for _,g in d.groupby('source')])}
    if any(v for w in audit.values() for v in w.values()):
        raise ValueError('molecule or backbone overlap')
    training,external=models(d,y,q)
    ds=losses(d,y,training,['source','protocol_id','group_id'])
    tab=ds.groupby(['source','protocol_id','model'],as_index=False)[['regret','hit']].mean()
    perf=tab.groupby(['source','model'],as_index=False)[['regret','hit']].mean()
    ratio=perf.pivot(index='model',columns='source',values='regret')
    ratio=ratio/ratio.loc['uniform']
    criterion=ratio.assign(worst=ratio.max(axis=1)).sort_index()
    choice=criterion.drop('uniform').worst.idxmin()
    assert choice in CANDIDATES
    write(out,'protocols.csv',tab)
    write(out,'development.csv',perf)
    write(out,'criterion.csv',criterion.reset_index().assign(selected=lambda d:d.model==choice))
    write(out,'all_predictions.csv',pd.concat([q[['pair_id']],external],axis=1))
    write(out,'predictions.csv',q[['pair_id']].assign(prior=external[choice]))
    report=dict(selected=choice,development_options=len(d),development_menus=d.group_id.nunique(),
                external_options=len(q),external_menus=q.group_id.nunique(),overlap=audit,
                files={p:digest(out/p) for p in ['protocols.csv','development.csv','criterion.csv',
                                                'all_predictions.csv','predictions.csv']})
    (out/'fit.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    print(criterion.to_string(),flush=True)
    print('FREE_PRIOR_READY',choice,report['files']['predictions.csv'],flush=True)


def score(out):
    fit_info=json.loads((out/'fit.json').read_text())
    for path,h in fit_info['files'].items():
        if digest(out/path)!=h:raise ValueError('changed input '+path)
    pred=pd.read_csv(out/'all_predictions.csv').set_index('pair_id',verify_integrity=True)
    chosen=pd.read_csv(out/'predictions.csv').set_index('pair_id',verify_integrity=True)
    best=fit_info['selected']
    assert chosen.prior.equals(pred[best])
    from frontier_external import outside,S,DIR
    f,y=outside()
    assert sorted(pred.index)==sorted(f.pair_id)
    z=pred.loc[f.pair_id].reset_index(drop=True)
    menu=losses(f,y,z,S.U)
    menu['arm']=np.where(menu.source=='2021_Golosov','recovered','external')
    teams=S.reduce(menu,c=['arm','model'])
    av=teams.groupby(['arm','model'],as_index=False)[['regret','hit']].mean()
    ref=pd.read_csv(DIR/'reviewed/estimates.csv').query("arm=='external' and policy=='uniform' and population=='primary'")
    u=av.query("arm=='external' and model=='uniform'")
    np.testing.assert_allclose(u[['regret','hit']].values,ref[['regret','hit']].values,atol=1e-11,rtol=0)
    for name,df in [('menus',menu),('teams',teams),('estimates',av)]:
        write(out,name+'.csv',df.assign(selected=df.model==best))
    print(av.to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--stage',choices=['fit','score','both'],default='both')
    a=p.parse_args()
    if not __debug__:raise RuntimeError('enable assertions')
    with rdBase.BlockLogs(),threadpool_limits(1):
        if a.stage in ['fit','both']:fit(a.out)
        if a.stage in ['score','both']:score(a.out)
