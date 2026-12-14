"""Small-instance enumeration, joint covariance, LP duality, hidden-value and replay tests."""
from pathlib import Path
import argparse,itertools as it,json
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.stats import norm
from scipy.integrate import quad
from threadpoolctl import threadpool_limits
import direct_guarantee as d
import budget_joint as b

def independent(C,mu,sigma,order,c,ids,y):
    # Construct all measurements in a single global block, no sequential updates.
    L=np.eye(len(mu))
    V=c.T@L[c.idx]
    j=[np.flatnonzero(c.ids==i)[0] for i in ids if i in c.ids]
    if len(j)==1:return None
    A=L[order[:,0]]-L[order[:,1]]
    if j:A=np.vstack((A,V[j[1:]]-V[j[0]]))
    mat=np.linalg.solve(A@C@A.T,A@C@V.T).T
    pred=V@mu+mat@A@(y-mu)
    sd=sigma*np.sqrt(np.maximum(0,np.diag(c.a@mat@A@C@V.T@c.a.T)))
    x=c.a@V@mu
    g=c.w@np.where(sd>1e-12,norm.pdf(x/np.maximum(sd,1e-14))*sd-
        abs(x)*norm.sf(abs(x)/np.maximum(sd,1e-14)),0)
    return g,pred

def checks():
    rng=np.random.default_rng(7394)
    block=0;plans=0;lp=0;maxlp=0.;err=0.
    for trial in range(5):
        n=11
        order=np.arange(4).reshape(2,2)
        products=[0,1,2,3,4,5,6,6,7,8,9]
        menus=[np.arange(4,7),np.arange(7,9),np.arange(9,11)]
        w=np.array([.2,.33,.47]);parts=b.components(menus,w,products)
        x=rng.normal(size=(n,5)); C=x@x.T+.125*np.eye(n)
        mu=rng.normal(size=n);sigma=.4
        yp=rng.normal(size=10)
        y=yp[products]
        tab,_=b.frontier(C,mu,sigma,order,parts)
        choices=[]
        for k in range(3):
            for mask in it.product([0,1],repeat=6):
                ids=tuple(np.arange(4,11)[[0,1,2,4,5,6]][np.array(mask,dtype=bool)])
                a=[independent(C,mu,sigma,order[:k],c,ids,y) for c in parts]
                if None in a:continue
                choices.append((k,len(ids),sum(i[0] for i in a)))
        for price,B in it.product(b.PRICES,range(17)):
            best=max(g for k,r,g in choices if (not r or price is not None) and 2*k+(price or 0)*r<=B)
            plan=b.choose(tab,B,price);val,(_,k,ids),_=plan
            err=max(err,abs(best-val))
            assert abs(best-val)<1e-9
            masked=np.full(n,np.nan)
            m=list(ids)+list(order[:k].ravel())
            masked[m]=y[m]
            pred=b.predict(plan,parts,order,mu,masked)
            for c in parts:
                _,z=independent(C,mu,sigma,order[:k],c,ids,y)
                np.testing.assert_allclose(pred[c.ids],z,atol=2e-10,rtol=0)
                block+=1
            plans+=1
    # Unbounded unmeasured coordinates force identical prior and posterior mass there.
    for size in range(2,8):
        for rep in range(35):
            p=rng.dirichlet(np.ones(size))
            val=rng.normal(size=size)
            e=rng.random(size)*.25
            val[rng.uniform(size=size)<.25]=np.nan
            q,bound=d.protected(p,val,e)
            ok=np.isfinite(val)
            assert np.all(q[~ok]==p[~ok])
            if ok.sum()<2:continue
            # Full interval vertex LP. Maximize a guaranteed gain t, p.v <= q.v - t.
            box=val[ok]+e[ok]*np.array(list(it.product([-1,1],repeat=int(ok.sum()))))
            res=linprog(np.r_[np.zeros(ok.sum()),-1.],A_ub=np.c_[-box,np.ones(len(box))],
                b_ub=-box@p[ok],A_eq=[np.r_[np.ones(ok.sum()),0.]],b_eq=[sum(p[ok])],
                bounds=[(0,None)]*int(ok.sum())+[(None,None)],method='highs')
            assert res.success
            maxlp=max(maxlp,abs(bound+res.fun),abs(bound-np.min(box@(q[ok]-p[ok]))))
            assert maxlp<1e-9
            lp+=1
    # Scalar expected values independently integrated, including zero conditional variance.
    for m,t in it.product([-1.,-.1,0.,.1,1.],[0.,.1,.7,3.]):
        v=b.benefit(np.array([m]),np.array([t*t]))[0]
        exp=0 if not t else quad(lambda z:(m+t*z)*norm.pdf(z),-m/t,np.inf)[0]-max(0,m)
        assert abs(exp-v)<1.e-9
    return dict(brute_optima=plans,max_gain_error=err,block_inversions=block,lp_checks=lp,
                lp_max_error=maxlp,integrals=20)

def files(path):
    raw=pd.read_csv(path/'budget/cells.csv')
    safe=pd.read_csv(path/'protected/cells.csv')
    assert len(raw)==6720 and len(safe)==7776
    assert np.all(safe.baseline-safe.regret+1e-10>=safe.guaranteed)
    assert np.all(safe.guaranteed>=0)
    for data in (raw,safe):
        assert np.all(data.spend<=data.budget)
        assert np.all((data.hit>=0)&(data.hit<=1+1e-10)) and np.all(data.regret>=-1e-11)
        for t in data.itertuples():
            reads=str(t.bought).split() if pd.notna(t.bought) else []
            assert len(set(reads))==len(reads)
            assert not reads or t.price!='off'
            assert 2*getattr(t,'reference_pairs',0)+len(reads)*(0 if t.price=='off' else int(t.price))==t.spend
    a=raw.query('arm=="AMLB" and cut=="primary" and policy=="reference"').sort_values('budget')
    b0=pd.read_csv(path/'amlb/primary_by_budget.csv').query('method=="agreement"').sort_values('budget')
    np.testing.assert_allclose(a[['regret','hit','run_hours']],b0[['regret_pp','hit','hours']],rtol=0,atol=2e-9)
    x=raw.query('arm=="external" and price=="1" and prior=="NH" and policy=="joint"')
    assert x.full_feasible.sum()==50 and x.reference_pairs.sum()==0
    return dict(joint_rows=len(raw),direct_rows=len(safe),cross_domain_replay=len(b0))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--source',type=Path,default=b.ROOT/'results/value')
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    with threadpool_limits(1):report=dict(**checks(),**files(args.source))
    args.out.write_text(json.dumps(report,indent=2)+'\n')
    print(report)
