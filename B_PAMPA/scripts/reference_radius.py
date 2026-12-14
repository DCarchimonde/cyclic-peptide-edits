"""B123. Exact worst-case decision radii for a fixed linear reference span.

This is a structural analysis after external scoring. No assay values, fitted
labels, or predictor scores enter any radius. Input kernels match B120.
"""
from itertools import product,combinations
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from rdkit import rdBase
from threadpoolctl import threadpool_limits
from design_benchmark import save,digest,tasks
from transfer_freeze import METHODS,inputs
from source_swap import STRUCTURE
import support_design as base

CUTOFF=1.e-10
LOCK=base.ROOT/'transfer_freeze'
def radius(g):
    """Exact active-set enumeration for menus of up to four alternatives."""
    n=len(g)
    if n==2:return .5*np.sqrt(max(0.,g[0,0]+g[1,1]-2*g[0,1]))
    diag=g.diagonal()
    for k in range(1,n+1):
        for face in combinations(range(n),k):
            a=np.array(face)
            part=g[np.ix_(a,a)]
            # 2G p + offset = diag G on a supporting face, sum p = 1
            system=np.ones((k+1,k+1))
            system[:k,:k]=2*part
            system[-1,-1]=0
            try:p=np.linalg.solve(system,np.r_[diag[a],1.])[:-1]
            except np.linalg.LinAlgError:continue
            if p.min() < -1.e-9:continue
            sq=diag-2*g[:,a]@p+p@part@p
            if sq.max()-sq[a].min()<1.e-9:return np.sqrt(max(0.,sq.max()))
    raise ArithmeticError('No enclosing sphere certificate')

def batch_radius(g):
    """Dual value gives a lower bound and farthest point an upper bound."""
    diag=np.diag(g)
    initial=np.full(len(g),1./len(g))
    solution=minimize(lambda p:p@g@p-p@diag,initial,jac=lambda p:2*g@p-diag,
        constraints=[dict(type='eq',fun=lambda p:p.sum()-1.,jac=lambda p:np.ones(len(p)))],
        bounds=[(0.,1.)]*len(g),method='SLSQP',options=dict(ftol=1.e-14,maxiter=1000))
    p=solution.x.clip(0.)
    p/=p.sum()
    lb=np.sqrt(max(0.,p@diag-p@g@p))
    ub=np.sqrt(max(0.,np.max(diag-2*g@p+p@g@p)))
    if ub-lb>1.e-6:raise ArithmeticError((lb,ub))
    return lb,ub

def residual(g,q,left,cut=CUTOFF):
    a=g[np.ix_(q,q)]
    if not len(left):return a,0
    b=g[:,left]-g[:,left+1]
    s=b[left]-b[left+1]
    d,u=np.linalg.eigh((s+s.T)/2)
    if d[0]<-1.e-9:raise ArithmeticError('Indefinite Gram')
    good=d>cut*d[-1]
    c=b[q]@(u[:,good]/np.sqrt(d[good]))
    return a-c@c.T,int(good.sum())

def radii(a,sizes):
    # Binary menus dominate. Compute their exact radii together.
    offset=sizes.cumsum()-sizes
    small=sizes==2
    i=offset[small]
    out=np.empty(len(sizes))
    out[small]=np.sqrt(np.maximum(0.,a[i,i]+a[i+1,i+1]-2*a[i,i+1]))*.5
    for j in np.flatnonzero(~small):
        k=offset[j]
        out[j]=radius(a[k:k+sizes[j],k:k+sizes[j]])
    return out

def choices(sizes,weights):
    allocation=np.repeat(np.arange(len(sizes)),sizes)
    actions=np.array(list(product(*(np.flatnonzero(allocation==p) for p in range(len(sizes))))))
    z=np.zeros((len(actions),len(allocation)))
    z[np.arange(len(z))[:,None],actions]=weights
    return z

def compute(out):
    out.mkdir(parents=True,exist_ok=False)
    opts,labels,_=inputs()
    sizes=labels.groupby('panel',sort=False).size().to_numpy()
    ext=labels.drop_duplicates('panel').reset_index(drop=True)
    weights=1./ext.groupby('backbone_id').pair_id.transform('size').to_numpy()/ext.backbone_id.nunique()
    z=choices(sizes,weights)
    assert z.shape==(144,14) and np.allclose(z.sum(1),1.)
    orders=pd.read_csv(LOCK/'orders.csv')
    fold_rows=[];external=[];joint=[];distributions=[]
    work,_=tasks()
    for t,identity in work:
        g=base.design_matrix(pd.concat([t.frame[STRUCTURE],opts[STRUCTURE]],ignore_index=True))
        np.testing.assert_allclose(g[:len(t.gram),:len(t.gram)],t.gram,rtol=0,atol=1.e-12)
        q=np.arange(len(t.frame),len(g))
        a=g[np.ix_(q,q)]
        raw=radii(a,sizes)
        start=t.menus.left.to_numpy()
        usable=np.flatnonzero((t.menus['size'].to_numpy()==2)&identity[2])
        for key,l,eps in [('none',[],CUTOFF),('all',start[usable],CUTOFF),('strict',start[usable],1.e-8),('loose',start[usable],1.e-12)]:
            a1,rank=residual(g,q,l,eps)
            x=radii(a1,sizes)
            if (x>raw+1.e-9).any():raise ArithmeticError('Radius increased')
            lb,ub=batch_radius(z@a1@z.T)
            joint.append(dict(donor=t.name,pool=key,references=len(l),rank=rank,cutoff=eps,
                  actions=len(z),lower=lb,upper=ub,mean_of_marginal_radii=weights@x,mean_ratio=weights@(x/raw)))
            for j,r in enumerate(ext.itertuples()):
                external.append(dict(donor=t.name,pool=key,parent_record=r.parent_record,radius=x[j],unmeasured=raw[j],ratio=x[j]/raw[j]))
        book=orders[orders.donor==t.name].set_index(['layout','policy']).menus
        fullsize=t.menus['size'].to_numpy()
        for k,(_,test,p) in enumerate(t.layouts):
            j=np.flatnonzero(np.repeat(test,fullsize))
            num=fullsize[test]
            init=radii(g[np.ix_(j,j)],num)
            test_ranks={}
            both=np.r_[j,q]
            for name in ('available',*METHODS):
                menu=p if name=='available' else np.array([int(v) for v in book.loc[k,name].split()])
                if not np.isin(menu,p).all():raise ValueError('Invalid purchases')
                a1,rank=residual(g,both,start[menu])
                rem=radii(a1[:len(j),:len(j)],num)
                if (rem>init+1.e-8).any() or min(init)<1.e-8:raise ArithmeticError('Degenerate radius')
                rem_ext=radii(a1[len(j):,len(j):],sizes)
                test_ranks[name]=rem
                fold_rows.append(dict(donor=t.name,layout=k,policy=name,queries=test.sum(),count=len(menu),
                      rank=rank,within_mean=(rem/init).mean(),external_mean=weights@(rem_ext/raw)))
                if name=='available':
                    distributions.extend(dict(donor=t.name,layout=k,parent=int(idx),ratio=r)
                              for idx,r in zip(np.flatnonzero(test),rem/init,strict=True))
                elif (rem<test_ranks['available']-1.e-7).any():raise ArithmeticError('Span nesting')
        print(t.name,'complete',flush=True)
    outfiles=dict(external=external,joint=joint,layouts=fold_rows)
    table=pd.DataFrame(distributions).groupby(['donor','parent']).ratio.mean().reset_index()
    outfiles['parents']=table
    for k,a in outfiles.items():pd.DataFrame(a).to_csv(out/(k+'.csv'),index=False)
    print(pd.DataFrame(joint).round(7).to_string(index=False))
    print(table.groupby('donor').ratio.describe().round(5).to_string())
    save(out/'status.json',dict(phase='B123, exploratory after external scoring',script=digest(__file__),full_layouts=200,
          comparison='Noiseless projection under unit-norm scores. All legal contrast observations are revealed in the full-span relaxation.',
          hashes={p.name:digest(p) for p in sorted(out.iterdir())}))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',required=True,type=Path)
    a=p.parse_args()
    with threadpool_limits(limits=1),rdBase.BlockLogs():compute(a.out)
