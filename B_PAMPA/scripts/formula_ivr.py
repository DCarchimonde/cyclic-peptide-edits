"""Query-only diagnostic added when the original formula reference orders coincided."""
from argparse import ArgumentParser
from functools import lru_cache
import json
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import rdBase
from threadpoolctl import threadpool_limits
import formula_ref as F


def order(k,pairs,bb,menus):
    i,j,w=F.pa._contrasts(menus,len(k))
    a,b=pairs.T
    u=k[:,a]-k[:,b]
    r=u[a]-u[b]+np.eye(len(a))*.25
    c=u[i]-u[j]
    h=(c.T*w)@c

    @lru_cache(None)
    def value(t):
        z=np.ix_(t,t)
        return float(np.trace(np.linalg.solve(r[z],h[z])))

    def merit(seq):return value(tuple(sorted(seq)))

    def candidates(fixed):
        return [t for t in range(len(bb)) if bb[t] not in bb[fixed]]

    chosen=[]
    for _ in range(8):
        chosen.append(max(candidates(chosen),key=lambda t:round(merit(chosen+[t]),12)))
    for s in range(8):
        def objective(t):
            x=chosen[:s]+[t]+chosen[s+1:]
            return sum(merit(x[:m]) for m in range(s+1,9))
        winner=max(candidates(chosen[:s]+chosen[s+1:]),key=lambda t:round(objective(t),12))
        if objective(winner)>objective(chosen[s])+1.e-10:chosen[s]=winner
    assert len(set(bb[chosen]))==8
    values=[]
    for t in range(1,9):
        z=chosen[:t]
        direct=(w[:,None]*c[:,z]*np.linalg.solve(r[np.ix_(z,z)],c[:,z].T).T).sum()
        assert abs(direct-merit(z))<1e-10
        values.append(merit(z))
    return pairs[chosen],values


def plan(ref,q,out,path):
    meta=json.loads((out/'lock.json').read_text())
    assert F.sha(path)==meta['manifest_sha256'] and F.sha(out/'orders.csv')==meta['orders_sha256']
    parent=pd.read_csv(out/'orders.csv')
    pairs=np.stack(F.L.menus(ref))
    bb=ref.backbone.values[pairs[:,0]]
    records=[]
    for src,z in q.groupby('source'):
        f=pd.concat([ref,z],ignore_index=True)
        for radius in F.RADII:
            k=F.kernel(f,radius)
            selected,values=order(k,pairs,bb,F.L.menus(f.iloc[len(ref):]))
            other=parent[(parent.source==src)&(parent.radius==radius)&(parent.policy=='greedy')]
            for t,(i,j) in enumerate(selected,1):
                ids=ref.pair_id.iloc[selected[:t,0]]
                records.append(dict(source=src,radius=radius,policy='ivr',pairs=t,cost=2*t,
                  left=f.pair_id[i],right=f.pair_id[j],backbone=f.backbone[i],
                  distinct_products=ref.variant_smiles.iloc[selected[:t].ravel()].nunique(),
                  reduction=values[t-1],same_as_greedy=set(ids)==set(other.left[:t])))
    return pd.DataFrame(records)


def score(ref,q,table,out,labels):
    y=F.S.observed(ref)
    index={v:i for i,v in enumerate(ref.pair_id)}
    frozen=[]
    for (src,r),z in table.groupby(['source','radius']):
        f=pd.concat([ref,q[q.source==src]],ignore_index=True)
        k=F.kernel(f,r)
        target=f.iloc[len(ref):]
        for t in range(1,9):
            p=np.array([[index[a],index[b]] for a,b in zip(z.left[:t],z.right[:t],strict=True)])
            pred=F.pa.decode(k,p,y[p[:,0]]-y[p[:,1]],target.index.values,ridge=.25)
            frozen.append((src,r,t,target.reset_index(drop=True),pred))
    obs=pd.read_csv(labels,dtype={'pair_id':str}).set_index('pair_id',verify_integrity=True)
    assert set(obs.index)==set(q.pair_id) and np.isfinite(obs.y).all()
    records=[]
    for src,r,t,z,pred in frozen:
        truth=obs.y.loc[z.pair_id].values
        for gid,g in z.groupby('group_id'):
            a=g.index
            win=pred[a].max()-pred[a]<=F.TOL
            gaps=truth[a].max()-truth[a]
            records.append((src,gid,r,'ivr',t,2*t,gaps[win].mean(),(gaps[win]<=F.TOL).mean(),
                            ' '.join(sorted(g.pair_id.values[win]))))
    key=['radius','policy','pairs','cost']
    metric=['regret','hit']
    menus=pd.DataFrame(records,columns=['source','group_id',*key,*metric,'top_ids'])
    src=menus.groupby(['source',*key],as_index=False)[metric].mean()
    curves=src.groupby(key,as_index=False)[metric].mean()
    avg=curves.groupby(['radius','policy'],as_index=False)[metric].mean()
    for name,frame in [('menus',menus),('sources',src),('estimates',curves),('prefixes',avg)]:
        F.save(frame,out/('ivr_'+name+'.csv'))
    print(avg.to_string(index=False),curves[curves.pairs==8].to_string(index=False))


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--metadata',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--stage',choices=['lock','score'],required=True)
    p.add_argument('--outcomes',type=Path)
    a=p.parse_args()
    if not __debug__:raise RuntimeError('enable assertions')
    if (a.stage=='score')!=(a.outcomes is not None):p.error('supply outcomes only for scoring')
    with rdBase.BlockLogs(),threadpool_limits(1):
        ref=F.bank()
        q=F.queries(a.metadata)
        table=plan(ref,q,a.out,a.metadata)
        path=a.out/'ivr_orders.csv'
        if a.stage=='lock':
            F.save(table,path)
            print(F.sha(path),table.groupby('radius').same_as_greedy.sum().to_dict())
        else:
            pd.testing.assert_frame_equal(pd.read_csv(path),table,rtol=1e-10,atol=1e-13)
            score(ref,q,table,a.out,a.outcomes)
