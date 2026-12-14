"""Piece counts and breakpoints for one randomized measurement. Purely synthetic."""
from argparse import ArgumentParser
from pathlib import Path
from itertools import product
import json
import numpy as np
import pandas as pd
from scipy.optimize import linprog,nnls
from threadpoolctl import threadpool_limits

def segments(n,c):
    if n<1 or not (0<c<1):raise ValueError('positive n and 0<c<1')
    j=(n+1)//2
    z=np.arange(j+1)/n
    r=.5*np.sqrt(1-c*z)
    d=r*(1-2*z)
    eta=np.diff(r)/np.diff(d)
    assert np.all(np.diff(np.r_[0,eta,1])>0)
    starts=np.r_[0.,eta]
    u=r[-1]-d[-1]*eta[-1]
    return starts,np.r_[r[:-1],u],np.r_[d[:-1],0.]

def check(n,c):
    # No assumption of exchangeability or aligned sign weights in this LP.
    v=np.eye(n,n+1)
    a=np.r_[np.full(n,np.sqrt(c/n)),np.sqrt(1-c)]
    s=np.array(list(product([-1.,1.],repeat=n)))
    r=np.array([nnls((-row[:,None]*v).T,a)[1]/2 for row in s])
    p=np.c_[-r[:,None]*s,r[:,None]*s,-np.ones(len(s))]
    mat=np.vstack([p,np.r_[np.ones(2*n),0.]])
    starts,alpha,beta=segments(n,c)
    stops=np.r_[starts[1:],1.]
    rows=[]
    for eta in np.r_[starts,(starts+stops)/2,1.]:
        t=min(float(eta),starts[-1])
        primal=max(r*(1-s.sum(axis=1)*t/n))
        formula=max(alpha-beta*eta)
        sol=linprog(np.r_[np.zeros(2*n),1],A_ub=mat,b_ub=np.r_[-r,eta],
                    method='highs-ds',options=dict(primal_feasibility_tolerance=1.e-9,dual_feasibility_tolerance=1.e-9))
        assert sol.success,sol.message
        w=np.maximum(0.,-sol.ineqlin.marginals[:-1])
        w/=w.sum()
        dual=w@r-eta*np.abs((w*r)@s).max()
        error=max(abs(dual-formula),abs(primal-formula),abs(sol.fun-formula))
        assert error<1.e-8,(n,c,eta,error)
        rows.append((n,c,eta,formula,primal,dual,sol.fun,error))
    return rows

def run(out):
    out.mkdir(exist_ok=True,parents=True)
    detail=[]; lines=[]
    for n in range(1,13):
        for c in [.1,.5,.75,.99]:
            x,y,b=segments(n,c)
            assert len(x)==(n+1)//2+1
            lines.extend((n,c,k,l,h,inter,slope) for k,(l,h,inter,slope) in
                         enumerate(zip(x,np.r_[x[1:],1.],y,b)))
            detail.extend(check(n,c))
    for nm,tab in [('segments',pd.DataFrame(lines,columns=['n','c','k','start','end','intercept','decay'])),
                    ('points',pd.DataFrame(detail,columns=['n','c','eta','formula','symmetric','dual','lp','error']))]:
        tab.to_csv(out/(nm+'.csv'),index=False,float_format='%.16g')
    d=dict(geometries=48,orthants=4*sum(2**n for n in range(1,13)),lp_checks=len(detail),
           pieces=len(lines),maximum_discrepancy=max(row[-1] for row in detail))
    (out/'checks.json').write_text(json.dumps(d,indent=2)+'\n')
    print(d)

if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('--out',type=Path,required=True)
    with threadpool_limits(1):
        run(ap.parse_args().out)
