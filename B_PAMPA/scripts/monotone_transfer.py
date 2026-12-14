"""Development-only fit and retrospective transport of monotone binary rules.

This is a follow-up to an outcome-aware upper bound. No tuning on calendar scores.
Hold non-binary decisions at the archived hard recommendation.
"""
from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from rdkit import rdBase
from threadpoolctl import threadpool_limits
from normalized_decision import probabilities,summarize
import frontier_external as F
L=F.L
FEATURES=['margin','projection','bias']

def rows(K,y,menus,order):
    i,start,p,d=probabilities(K,order,y[order[:,0]]-y[order[:,1]],menus)
    sc=summarize(y[i],start,p)
    g,u=sc['hard'],sc['uniform']
    size=np.diff(np.r_[start,len(i)])
    b=size==2
    pair=np.cumsum(np.r_[0,(size*(size-1)//2)[:-1]])[b]
    M=np.zeros_like(g[0]); E=M.copy(); B=M.copy()
    M[b]=np.abs(d['margin'][pair])
    E[b]=np.maximum(0.,1.-d['residual'][pair]/d['full'][pair,None])
    B[b]=np.abs(2*p['minimax'][start[b]]-1)
    return pd.DataFrame(dict(index=np.repeat(i[start],8),size=np.repeat(size,8),
        margin=M.ravel(),projection=E.ravel(),bias=B.ravel(),hard=g[0].ravel(),
        uniform=u[0].ravel(),hit_h=g[1].ravel(),hit_u=u[1].ravel()))

def train(out):
    f=L.bank_data().reset_index(drop=True)
    y=pd.read_csv(L.m.EDITS,usecols=['pair_id','variant_y']).set_index('pair_id').loc[f.pair_id,'variant_y'].to_numpy()
    K=L.base.design_matrix(f)
    ix=dict(zip(f.pair_id,f.index))
    pairs={m[0]:m for m in L.menus(f) if len(m)==2}
    target={p:[m for m in L.menus(q) if len(m)==2] for p,q in f.groupby('protocol_id')}
    ds=[]
    for t in pd.read_csv(F.ROOT/'development/orders.csv').itertuples():
        if not target[t.protocol]:continue
        order=np.stack([pairs[ix[g]] for g in t.order.split()])
        assert not (f.source[order.ravel()]==t.target).any()
        d=rows(K,y,target[t.protocol],order)
        ds.append(d.assign(source=t.target,protocol=t.protocol,policy=t.policy))
    data=pd.concat(ds,ignore_index=True)
    ids=sorted(data.source.unique())
    n=data.groupby('source').protocol.nunique()
    mass=(data.uniform-data.hard)/data.groupby('protocol').hard.transform('size')/data.source.map(n)
    payoff=pd.DataFrame({s:mass*(data.source==s) for s in ids})
    assert len(ids)==2
    steps=[]
    for feature in FEATURES:
        score=data[feature]
        # A threshold is the smallest included *observed* positive value.
        gains=payoff.groupby(score).sum().sort_index(ascending=False)
        gains=gains[gains.index>0.].cumsum()
        steps.append(gains.rename_axis('threshold').reset_index().assign(feature=feature))
    results=[]
    for label,arm in zip(FEATURES+['hull'],steps+[pd.concat(steps)]):
        arm=arm.copy().reset_index(drop=True)
        # Discard dominated steps in two dimensions. Verify against the full
        # table by the dual, including the zero step. No binning of scores.
        raw=arm[ids].to_numpy()
        arm=arm.sort_values(ids,ascending=False,kind='stable')
        arm=arm[arm[ids[1]].cummax().shift(fill_value=-np.inf)<arm[ids[1]]].reset_index(drop=True)
        A=np.vstack([arm[ids].to_numpy(),[0.,0.]])
        sol=linprog(np.r_[np.zeros(len(A)),-1.],A_ub=np.column_stack([-A.T,np.ones(2)]),
              b_ub=np.zeros(2),A_eq=np.r_[np.ones(len(A)),0.][None],b_eq=[1.],
              bounds=[(0,None)]*len(A)+[(None,None)],method='highs-ds',
              options=dict(primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10))
        assert sol.success,sol.message
        weights=sol.x[:-1]
        dual=-sol.ineqlin.marginals
        gains=weights@A
        assert abs(gains.min()-max(0.,np.max(raw@dual)))<2e-9 and min(dual)>=-1e-10
        for j in np.flatnonzero(weights>1.e-10):
            feature,cut=('never',1.) if j==len(arm) else arm.loc[j,['feature','threshold']]
            results.append(dict(family=label,feature=feature,threshold=cut,mass=weights[j],
                    steps=len(raw),dev_rows=len(data),**{'protocols_'+s:n[s] for s in ids},
                    **{'gain_'+s:v for s,v in zip(ids,gains)},**{'dual_'+s:v for s,v in zip(ids,dual)}))
    fit=pd.DataFrame(results)
    fit.to_csv(out/'fit.csv',index=False,float_format='%.17g')
    print(fit.to_string(index=False))

def transfer(out):
    fit=pd.read_csv(out/'fit.csv',float_precision='round_trip')
    f,y=F.outside()
    K=L.base.design_matrix(f)
    lookup=dict(zip(f.pair_id,f.index))
    ds=[]
    for arm,end,ref,q,sub in F.instances(f):
        for pol in F.POLICIES:
            path=sub[sub.policy==pol]
            order=np.column_stack([path[v].map(lookup).to_numpy() for v in ('left','right')])
            assert order.shape==(8,2) and set(order.ravel())<=set(ref.index)
            r=rows(K,y,L.menus(q),order)
            for col in F.S.U:r[col]=r['index'].map(f[col])
            for family,tab in fit.groupby('family'):
                w=np.zeros(len(r))
                for t in tab.itertuples():
                    if t.feature!='never':w+=t.mass*(r[t.feature].values>=t.threshold)
                assert w.min()>=0 and w.max()<1.+1e-10
                w[r['size']>2]=1.
                ds.append(r[F.S.U].assign(experiment=arm,cutoff=end,policy=pol,family=family,
                    regret=w*r.hard+(1.-w)*r.uniform,hit=w*r.hit_h+(1.-w)*r.hit_u))
    g=F.S.reduce(pd.concat(ds,ignore_index=True),c=['experiment','cutoff','policy','family'])
    av=g.groupby(['experiment','cutoff','policy','family'],as_index=False)[F.S.METRIC].mean()
    g.to_csv(out/'teams.csv',index=False,float_format='%.13g')
    av.to_csv(out/'estimates.csv',index=False,float_format='%.13g')
    print(av[av.policy=='leading'].pivot(index='family',columns=['experiment','cutoff'],values='regret').round(8).to_string())

if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('stage',choices=['train','transfer'])
    args=ap.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    with rdBase.BlockLogs(),threadpool_limits(1):
        (train if args.stage=='train' else transfer)(args.out)
