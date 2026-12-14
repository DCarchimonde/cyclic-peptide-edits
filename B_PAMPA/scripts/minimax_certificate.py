"""B129. Certify fixed-budget joint minimax values by lower bounds shared across panels.

This compares worst-case geometry. It does not read quantitative permeability
outcomes or choose references on their measured performance.
"""
from pathlib import Path
from itertools import product,combinations
import argparse
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from threadpoolctl import threadpool_limits
from rdkit import rdBase
import reviewed_external as reviewed
from reviewed_external import L,S,DIR,m,base,bench

TOL=2.e-7
def joint(t):
    # Subtract a common translation from each menu for numerical stability.
    rows=[]
    for ix in L.menus(t.reset_index(drop=True)):
        g=t.iloc[ix[0]]
        same=t[t.source==g.source]
        w=1./(t.source.nunique()*same.backbone.nunique()*same[same.backbone==g.backbone].group_id.nunique())
        rows.append(w*np.eye(len(t))[ix])
    x=np.asarray([np.sum(v,axis=0) for v in product(*rows)])
    np.testing.assert_allclose(x.sum(1),1.,rtol=0,atol=1.e-12)
    return x-x.mean(axis=0)

def sphere(z,x):
    """Lower and upper radius and a valid dual cut from an active action set."""
    diag=((x@z)*x).sum(axis=1)
    active=[int(diag.argmax())]
    weights=np.ones(1)
    for _ in range(80):
        a=x[active]
        g=a@z@a.T
        def fun(v):
            return v@g@v-v@np.diag(g),2*g@v-np.diag(g)
        if len(active)>1:
            scale=max(1e-10,np.max(np.abs(g)))
            opt=minimize(lambda v:tuple(u/scale for u in fun(v)),weights,jac=True,method='SLSQP',
                        bounds=[(0.,1.)]*len(a),constraints=[dict(type='eq',fun=lambda v:v.sum()-1.,
                        jac=lambda v:np.ones_like(v))],options=dict(ftol=1.e-14,maxiter=400))
            weights=np.maximum(opt.x,0.)
            weights/=weights.sum()
        c=weights@a
        cut=(a.T*weights)@a-np.outer(c,c)
        lower=np.sqrt(max(0.,np.sum(z*cut)))
        dist=diag-2*x@(z@c)+c@z@c
        j=int(dist.argmax())
        upper=np.sqrt(max(0.,dist[j]))
        if upper-lower<TOL/2:
            return lower,upper,cut
        if j in active:
            # Solve the linear equal-distance equations on the active face.
            keep=weights>1e-9
            a=a[keep]
            g=a@z@a.T
            sys=np.ones((len(a)+1,)*2)
            sys[:-1,:-1]=2*g
            sys[-1,-1]=0.
            v=np.linalg.lstsq(sys,np.r_[np.diag(g),1.],rcond=None)[0][:-1]
            v=np.maximum(v,0.)
            v/=v.sum()
            c=v@a
            cut=(a.T*v)@a-np.outer(c,c)
            lower=np.sqrt(max(0.,np.sum(z*cut)))
            upper=np.sqrt(max(0.,(diag-2*x@(z@c)+c@z@c).max()))
            if upper-lower<TOL/2:return lower,upper,cut
            raise ArithmeticError(('incomplete sphere certificate',lower,upper))
        active.append(j)
        weights=np.r_[weights,0.]
    raise ArithmeticError('active set size')

def minimize_union(z,x):
    """Each probability vector is a simultaneous lower bound on every Gram."""
    n=len(z)
    cut=x.T@x/len(x)-np.outer(x.mean(axis=0),x.mean(axis=0))
    lb=np.einsum('kij,ij->k',z,cut)
    incumbent=float('inf')
    winner=None
    for i in range(n+1):
        idx=lb.argmin()
        if incumbent-np.sqrt(max(0.,lb[idx]))<=TOL:
            return int(winner),np.sqrt(max(0.,lb[idx])),incumbent,i
        lo,up,cut=sphere(z[idx],x)
        if up<incumbent:
            incumbent=up
            winner=idx
        lb=np.maximum(lb,np.einsum('kij,ij->k',z,cut))
        assert abs(np.sqrt(max(0.,lb[idx]))-lo)<TOL
    raise ArithmeticError('panel certificate')

def all_residual(k,t,pairs,bb,n):
    j=np.array([s for s in combinations(range(len(bb)),n) if len(set(bb[list(s)]))==n],int)
    ii=t.index.values
    left,right=pairs.T
    h=k[:,left]-k[:,right]
    r=h[left]-h[right]+base.RIDGE*np.eye(len(left))
    b=h[ii]
    z=k[np.ix_(ii,ii)]
    blocks=[]
    for part in np.array_split(j,max(1,len(j)//1024)):
        u=r[part[:,:,None],part[:,None,:]]
        v=b.T[part]
        blocks.append(z-v.swapaxes(1,2)@np.linalg.solve(u,v))
    return z,j,np.concatenate(blocks)

def check():
    """Compare with full subset and joint-action enumeration in tiny instances."""
    from reference_radius import radius
    rng=np.random.default_rng(20261214129)
    for dim in [2,3,7]:
        mats=rng.normal(size=(21,dim,dim+1))
        z=mats@mats.swapaxes(1,2)
        for n in range(2,6):
            x=rng.normal(size=(n,dim))
            x-=x.mean(axis=0)
            winner,lo,hi,_=minimize_union(z,x)
            values=[radius(x@g@x.T) for g in z]
            assert lo-1.e-9<=min(values)<=hi+1.e-9 and abs(hi-values[winner])<=TOL
    # With block-correlated errors, residuals in the augmented Hilbert space agree.
    for _ in range(32):
        a=rng.normal(size=(8,10)); h=rng.normal(size=(5,10))
        c=rng.normal(size=(5,4))
        noise=np.c_[c,.5*np.eye(5)]
        d=np.c_[h,noise]
        options=np.c_[a,np.zeros((8,noise.shape[1]))]
        z=options@(np.eye(d.shape[1])-np.linalg.pinv(d)@d)@options.T
        expected=a@a.T-a@h.T@np.linalg.solve(h@h.T+noise@noise.T,h@a.T)
        np.testing.assert_allclose(z,expected,rtol=0,atol=1.e-10)

def run(df,out):
    check()
    out.mkdir(parents=True,exist_ok=True)
    tab=[]
    orders=pd.read_csv(DIR/'reviewed/orders.csv').query('arm=="external"')
    k=base.design_matrix(df)
    for team,t in df.groupby('cluster'):
        f=df.loc[df.cluster!=team]
        pairs=np.array([a for a in L.menus(f) if len(a)==2])
        bb=f.loc[pairs[:,0],'backbone'].to_numpy()
        x=joint(t)
        lookup=dict(zip(f.loc[pairs[:,0],'pair_id'],range(len(pairs))))
        for n in [1,2,3,4,5,6,7,8]:
            orig,ids,z=all_residual(k,t,pairs,bb,n)
            idx,lo,hi,count=minimize_union(z,x)
            initial=sphere(orig,x)[1]
            row=dict(team=team,cost=2*n,actions=len(x),sets=len(z),cuts=count,initial=initial,
                     certified_lower=lo,certified_upper=hi,fraction=hi/initial,
                     attaining_set=' '.join(df.loc[pairs[ids[idx],0],'pair_id']))
            for name in ['greedy','exchange','leading','radius','D_nested','D_fixed']:
                seq=orders[(orders.held==team)&(orders.policy==name)]
                seq=seq[seq.cost==2*n] if name=='D_fixed' else seq[seq.cost<=2*n]
                selected=sorted(lookup[u] for u in seq.left)
                j=np.flatnonzero(np.all(ids==selected,axis=1)).item()
                bound=sphere(z[j],x)[1]
                assert bound+TOL>=lo
                row[name]=bound
            tab.append(row)
    result=pd.DataFrame(tab)
    print(result[result.cost==16][['team','actions','sets','cuts','fraction','leading','exchange','certified_upper']])
    print('total sets',result.sets.sum(),'bounds',float((result.certified_upper-result.certified_lower).abs().max()))
    result.to_csv(out/'certificates.csv',float_format='%.13g',index=False)
    bench.save(out/'verification.json',dict(budget_problems=len(result),joint_radius_checks=12,
        augmented_noise_checks=32,admissible_sets=int(result.sets.sum()),tolerance=TOL,
        gap=float((result.certified_upper-result.certified_lower).abs().max()),
        labels_used=False,orders=bench.digest(DIR/'reviewed/orders.csv'),
        results=bench.digest(out/'certificates.csv')))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    with threadpool_limits(limits=1),rdBase.BlockLogs():
        z=S.check()
        run(z[~z.source.isin(reviewed.EXCLUDE)].reset_index(drop=True),p.parse_args().out)
