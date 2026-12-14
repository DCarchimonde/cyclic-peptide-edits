"""Post hoc count-resolution audit. Preserve the B131-132 frozen tables."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import rdBase
from threadpoolctl import threadpool_limits
import frontier_external as F
from normalized_decision import probabilities,summarize
L=F.L

def kernels(x):
    # Each coordinate counts at most two sites. Constant lifting distinguishes
    # positive multiples and maps the origin to a valid unit vector.
    def norm(h):
        return h/np.maximum(np.linalg.norm(h,axis=1,keepdims=True),1e-12)
    assert np.max(x)<=2
    return dict(shell=norm(x), counts=x/np.sqrt(12), lifted=norm(np.c_[np.ones(len(x)),x]))

def audit(f,y,x,rows):
    for m in L.menus(f):
        for i,j in combinations(m,2):
            rows.append((f.source[i],f.group_id[i],f.pair_id[i],f.pair_id[j],
              *x[i].astype(int),*x[j].astype(int),abs(y[i]-y[j]),
              *[int(np.linalg.norm(z[0]-z[1])<1e-12) for z in kernels(x[[i,j]]).values()]))

def fit(f,y,x,designs):
    for key,z in kernels(x).items():
        k=z@z.T
        for tag, menus, order in designs:
            idx,starts,p,diag=probabilities(k,order,y[order[:,0]]-y[order[:,1]],menus)
            for rule in ['hard','minimax']:
                a,b=summarize(y[idx],starts,{rule:p[rule]})[rule]
                yield tag,key,rule,idx[starts],a.mean(axis=1),b.mean(axis=1)

def run(out):
    out.mkdir(exist_ok=True,parents=True)
    rows=[]
    d=L.bank_data().reset_index(drop=True)
    values=pd.read_csv(L.m.EDITS,usecols=['pair_id','variant_y']).set_index('pair_id').loc[d.pair_id,'variant_y'].to_numpy()
    x=np.asarray([L.state(r)[1] for r in d.itertuples()],float)
    audit(d,values,x,rows)
    ix=dict(zip(d.pair_id,d.index))
    pairs={m[0]:m for m in L.menus(d) if len(m)==2}
    target={p:L.menus(q) for p,q in d.groupby('protocol_id')}
    paths=[]
    for t in pd.read_csv(F.ROOT/'development/orders.csv').itertuples():
        order=np.stack([pairs[ix[g]] for g in t.order.split()])
        assert not (d.source[order.ravel()]==t.target).any()
        paths.append(((t.target,t.protocol,t.rep,t.policy),target[t.protocol],order))
    dev=[(*tag,k,rule,a.mean(),b.mean()) for tag,k,rule,_,a,b in fit(d,values,x,paths)]
    dr=pd.DataFrame(dev,columns=['source','protocol','draw','policy','view','rule','regret','hit'])
    dt=dr.groupby(['source','policy','view','rule'],as_index=False)[['regret','hit']].mean()
    d0=pd.read_csv(F.ROOT/'development/scores.csv').rename(columns={'target':'source'})
    ct=dt[dt.view=='shell'].merge(d0,on=['source','policy','view','rule'],validate='1:1')
    assert len(ct)==12
    for k in ['regret','hit']:
        np.testing.assert_allclose(ct[k+'_x'],ct[k+'_y'],atol=1e-11,rtol=0)
    f,y=F.outside()
    x=L.matrices(f)[-1]
    audit(f,y,x,rows)
    a=pd.DataFrame(rows,columns=['source','group','i','j','i3','i2','i1','j3','j2','j1','gap','shell','counts','lifted'])
    assert (a.counts==a.lifted).all() and (a.shell>=a.lifted).all()
    a['collapse']=a.shell-a.counts
    a['positive']=a['collapse']*(a.gap>1.e-7)
    audit_summary=a.groupby('source',as_index=False).agg(pairs=('i','size'),cosine_ties=('shell','sum'),
             raw_ties=('counts','sum'),induced_by_scaling=('collapse','sum'),induced_nonzero=('positive','sum'))
    paths=[]
    lookup=dict(zip(f.pair_id,f.index))
    for arm,end,ref,q,sub in F.instances(f):
        for pol,p in sub[sub.policy.isin(F.POLICIES)].groupby('policy'):
            order=np.column_stack([p[v].map(lookup).to_numpy() for v in ('left','right')])
            assert order.shape==(8,2) and set(order.ravel())<=set(ref.index)
            paths.append(((arm,end,pol),L.menus(q),order))
    rows=[]
    for tag,k,rule,i,a1,b1 in fit(f,y,x,paths):
        for j,loss,hit in zip(i,a1,b1):
            rows.append((*tag,k,rule,*f.loc[j,F.S.U],loss,hit))
    tab=pd.DataFrame(rows,columns=['experiment','cutoff','policy','view','rule',*F.S.U,'regret','hit'])
    team,met=F.aggregate(tab,[])
    ct=met[met.view=='shell'].merge(pd.read_csv(F.ROOT/'transfer/estimates.csv',dtype={'cutoff':str}),
                                   on=['experiment','cutoff','policy','view','rule'],validate='1:1')
    assert len(ct)==36
    for k in ['regret','hit']:
        np.testing.assert_allclose(ct[k+'_x'],ct[k+'_y'],atol=1e-11,rtol=0)
    for name,t in [('pairs',a),('summary',audit_summary),('development',dt),('transfer',met),('teams',team)]:
        t.to_csv(out/(name+'.csv'),index=False,float_format='%.13g')
    print(audit_summary.to_string(index=False))
    print(met[met.policy=='leading'].pivot(index=['view','rule'],columns=['experiment','cutoff'],values='regret').round(6).to_string())

if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    with rdBase.BlockLogs(),threadpool_limits(1):
        run(p.parse_args().out)
