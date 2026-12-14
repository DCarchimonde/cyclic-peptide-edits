"""Precompute direct allocations on formula menus and assess frozen plans separately."""
import argparse
import hashlib
import itertools as it
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem,rdBase
from rdkit.Chem import rdFingerprintGenerator
from scipy.linalg import solve
from threadpoolctl import threadpool_limits

import budget_joint as b
import direct_guarantee as dg
import free_prior as fp
import multicentre_lock as L

SHA='3f2ba2f9fac600a8e1507e9a419dd4ccd9dde70c6f1834f3b839b3ac6543cb95'
KEY=['ordering','scope','prior','radius','policy']
MODELS=['safe','exposure','complete']
EPS=(0.,.01,.05)
SCALE=.4
def digest(p):
    return hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest()


def save(out,key,x):
    x.to_csv(out/(key+'.csv'),index=False,lineterminator='\n',float_format='%.16g')


def kernel(s):
    gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,includeChirality=True,fpSize=2048)
    bits=np.asarray([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(g)) for g in s],float)
    joint=bits@bits.T
    n=bits.sum(axis=1)
    return joint/(n[:,None]+n[None,:]-joint)


def train(t):
    d=L.bank_data().reset_index(drop=True)
    assert len(d)==2336 and d.group_id.nunique()==1094
    labels=pd.read_csv(L.m.EDITS,usecols=['source','pair_id','variant_y'])
    y=labels[labels.source.isin(L.base.SOURCES)].set_index('pair_id',verify_integrity=True).loc[d.pair_id,'variant_y']
    x=pd.concat([d,t],ignore_index=True)
    n=len(d)
    K=kernel(x.variant_smiles)
    P=fp.center(x)
    C=P@(P@K).T
    coef=solve(C[:n,:n]+.125*np.eye(n),P[:n,:n]@y.to_numpy(),assume_a='pos')
    fitted=P[n:,n:]@(C[n:,:n]@coef)
    assert np.max(abs(pd.Series(fitted).groupby(t.group_id).mean()))<1.e-10
    return fitted,K[n:,n:]


def plans(menus,w,products,cov,mu,e):
    parts=b.components(menus,w,products)
    assert all(len(c.ids)<=12 and len(c.local)==1 for c in parts)
    check,mapping=dg.design(parts,cov,mu,SCALE,e)
    # Same local utilities, extended beyond the original sixteen-read capacity.
    items={p:[] for p in MODELS}
    for m,ids,weight,prior in mapping:
        assert np.array_equal(m,ids)
        G=dg.plan_menu(m,cov,mu,SCALE,e)
        local={p:[] for p in MODELS}
        for count in [0,*range(2,len(ids)+1)]:
            for subset in it.combinations(ids,count):
                mask=np.isin(ids,subset)
                gain=prior[mask]@G[np.ix_(mask,mask)].max(axis=1) if count else 0.
                utilities=[gain,prior[mask].sum(),float(mask.all())]
                for policy,utility in zip(MODELS,utilities,strict=True):
                    local[policy].append((count,tuple(subset),weight*utility,0.,None))
        for p in MODELS:items[p].append(local[p])
    for p in MODELS:
        table={0:b.knapsack(items[p],cap=len(mu))}
        for budget in range(len(mu)+1):
            score,(cost,_,ids),_=b.choose(table,budget,1)
            if budget<=16:
                original=b.choose(check[p],budget,1)
                assert original[1]==(cost,0,ids) and abs(score-original[0])<1.e-12
            yield p,budget,float(score),ids


def scopes(x):
    yield 'pooled',x
    for s,t in x.groupby('source'):yield s,t
    for title,mask in [('pooled_lite',x.archive=='lite'),('pooled_swe',x.archive=='swe'),
                       ('pooled_omit_cooper',x.source!='2026_Cooper')]:
        yield title,x[mask]


def groups(t):
    menus=[g.index.to_numpy() for _,g in t.groupby('group_id',sort=False)]
    src=t.groupby('source').group_id.nunique()
    weights=[1./(len(src)*src[t.loc[j[0],'source']]) for j in menus]
    assert abs(sum(weights)-1)<1.e-12
    return menus,weights


def freeze(args):
    assert digest(args.metadata)==SHA
    x=pd.read_csv(args.metadata)
    assert x.variant_smiles.is_unique and x.pair_id.is_unique
    mu,K=train(x)
    out=args.out
    out.mkdir(exist_ok=True,parents=True)
    x['archive']=np.where(x.pair_id.str.startswith('p_MC-'),'swe','lite')
    x['kernel']=mu
    x['flat']=0.
    save(out,'manifest',x.drop(columns=['variant_smiles']))
    records=[]
    for ordering,whole in [('forward',x),('reverse',x.iloc[::-1])]:
        for scope,t in scopes(whole):
            ii=t.index.to_numpy()
            t=t.reset_index(drop=True)
            cov=.75*K[np.ix_(ii,ii)]+.25*np.eye(len(t))
            m,w=groups(t)
            for prior,e in it.product(['kernel','flat'],EPS):
                for p,budget,utility,ids in plans(m,w,list(t.variant_smiles),cov,t[prior].values,e):
                    names=' '.join(t.pair_id[list(ids)])
                    records.append((ordering,scope,prior,e,p,len(t),budget,len(ids),utility,names))
    plans_frame=pd.DataFrame(records,columns=[*KEY,'n','budget','cost','criterion','bought'])
    assert not plans_frame.duplicated(KEY+['budget']).any()
    save(out,'plans',plans_frame)
    lock=dict(structural_sha256=SHA,rows=len(plans_frame),ridge=.125,scale=SCALE,
              manifest=digest(out/'manifest.csv'),plans=digest(out/'plans.csv'))
    lock['implementation']=digest(Path(__file__))
    (out/'lock.json').write_text(json.dumps(lock,indent=2)+'\n')
    print(lock)


def evaluate(args):
    """Only called after explicit release of target values to the assessor."""
    lock=json.loads((args.frozen/'lock.json').read_text())
    for name in ['manifest','plans']:
        assert digest(args.frozen/(name+'.csv'))==lock[name]
    x=pd.read_csv(args.frozen/'manifest.csv',float_precision='round_trip')
    z=pd.read_csv(args.frozen/'plans.csv',keep_default_na=False,float_precision='round_trip')
    y=pd.read_csv(args.outcomes).set_index('pair_id',verify_integrity=True).y
    assert set(y.index)==set(x.pair_id) and np.isfinite(y).all()
    rows=[]
    subsets=dict(scopes(x))
    for (scope,prior),sub in z.groupby(['scope','prior']):
        t=subsets[scope].reset_index(drop=True)
        mu=t[prior].values
        menus,w=groups(t)
        truth=y.loc[t.pair_id].values
        cache={}
        for row in sub.itertuples():
            purchased=row.bought.split()
            assert len(set(purchased))==len(purchased)==row.cost<=row.budget
            key=(row.radius,tuple(sorted(purchased)))
            if key not in cache:
                visible=y.loc[purchased].reindex(t.pair_id).values
                base=loss=hit=cert=priorhit=changed=0.
                for j,h in zip(menus,w):
                    p=b.probs(mu[j])
                    choice,gain=dg.protected(p,visible[j],row.radius)
                    target=truth[j]
                    gap=target.max()-target
                    assert gain>=0. and (choice-p)@target+1.e-12>=gain
                    assert np.all(choice[~np.isfinite(visible[j])]==p[~np.isfinite(visible[j])])
                    if row.radius==0.:assert abs((choice-p)@target-gain)<1.e-10
                    base+=h*(p@gap)
                    priorhit+=h*(p@(gap<=b.TOL))
                    loss+=h*(choice@gap)
                    hit+=h*(choice@(gap<=b.TOL))
                    changed+=int(abs(choice-p).max()>1.e-10)
                    cert+=h*gain
                cache[key]=[base,loss,base-loss,cert,priorhit,hit,changed]
            rows.append([*[getattr(row,k) for k in KEY],row.n,row.budget,row.cost,*cache[key]])
    measures=['n','budget','cost','baseline','regret','gain','guaranteed','prior_hit','hit','changed']
    a=pd.DataFrame(rows,columns=[*KEY,*measures])
    assert len(a)==lock['rows'] and (a.gain>=a.guaranteed-1.e-10).all()
    local=a[~a.scope.str.startswith('pooled')].copy()
    out=args.out
    out.mkdir(exist_ok=True,parents=True)
    save(out,'curves',a)
    source=local[local.budget==np.maximum(2,np.ceil(local.n/4))]
    save(out,'sources',source)
    final=[]
    for title,part in scopes(x):
        if not title.startswith('pooled'):continue
        use=source[source.scope.isin(part.source)]
        g=use.assign(scope=title.replace('pooled','local')).groupby(KEY,as_index=False)
        agg=g[measures].mean()
        agg[['n','cost','budget','changed']]=g[['n','cost','budget','changed']].sum()[['n','cost','budget','changed']]
        final.append(agg)
    summary=pd.concat(final+[a[a.scope.str.startswith('pooled')&(a.budget==np.ceil(a.n/4))]])
    save(out,'quarter',summary)
    primary=summary.query("ordering=='forward' and radius==0 and scope in ['local','pooled']")
    print(primary.to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    sub=p.add_subparsers(dest='mode',required=True)
    q=sub.add_parser('freeze')
    q.add_argument('--metadata',type=Path,required=True)
    s=sub.add_parser('score')
    s.add_argument('--outcomes',type=Path,required=True)
    s.add_argument('--frozen',type=Path,required=True)
    for subparser in (q,s):subparser.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if not __debug__:raise RuntimeError('Enable assertions')
    with threadpool_limits(1),rdBase.BlockLogs():
        (freeze if a.mode=='freeze' else evaluate)(a)
