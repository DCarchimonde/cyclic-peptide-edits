"""B113. A rank alignment bonus for selecting measurements using frozen forecasts."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import choice_value as cv
import design_benchmark as bench
import support_design as base
import query_design as qd

PRIMARY='direction_bonus'
PLAN=dict(use_donor=False,
    question='Can a pair whose hypothetical measured sign would transfer the ranking of frozen predictors improve acquisition?',
    inputs=list(base.PRIORS[1:]),
    formula='Average agreement of pair sign times original-kernel query contrast sign with the predicted query sign. Average within parent, then across parents and predictors. Add log(1+agreement) to each log-variance contribution. Use a single forward exchange sweep.',
    primary=PRIMARY,diagnostics=['no_exchange','sign_alignment_alone','amplitude_bonus','concordance_bonus','sign_bonus_half','teacher_0','teacher_1','teacher_2'],
    history='B113 development, on the two studies used for B93-B112. Archive forecasts fit outside each target series.')

def ordered(cov,bb,weight):
    n=len(weight)
    r=cov+base.RIDGE*np.eye(n)
    # Multiplication of both axes adds sum_j log(weight[j]) to a subset log determinant.
    x=r*np.sqrt(weight[:,None]*weight[None,:])
    diag=np.diag(x).copy()
    u=[]
    ok=np.ones(n,bool)
    picks=[]
    for _ in range(8):
        k=int(np.argmax(np.where(ok,diag,-np.inf)))
        picks.append(k)
        ok[bb==bb[k]]=False
        v=x[:,k].copy()
        for a in u:v-=a*a[k]
        v/=np.sqrt(v[k])
        u.append(v)
        diag-=v*v
    world=cv.World(x,np.empty((0,n)),0.)
    final,_=cv.exchange((world,),np.empty(0),bb,picks,volume=True)
    return np.array(picks),np.array(final)

def contrasts(menus,test):
    first=[]; second=[]; wt=[]
    for i,n in menus.loc[test,['left','size']].itertuples(index=False,name=None):
        a,b=np.triu_indices(n,1)
        first.extend(i+a);second.extend(i+b);wt.extend([1./len(a)]*len(a))
    return np.array(first),np.array(second),np.array(wt)/test.sum()

def build(t):
    bb=pd.factorize(t.menus.backbone_id,sort=True)[0]
    teachers=t.frame[PLAN['inputs']].to_numpy()
    unique=np.unique(np.concatenate([p for _,_,p in t.layouts]))
    starts=t.menus.left.to_numpy()
    u=starts[unique]
    cov=qd.contrast_kernel(t.gram,u,u+1,u,u+1)
    out={}
    for _,test,p in t.layouts:
        a=starts[p]
        i,j,w=contrasts(t.menus,test)
        cross=qd.contrast_kernel(t.gram,i,j,a,a+1)
        q=teachers[i]-teachers[j]
        d=teachers[a]-teachers[a+1]
        basis=np.sign(cross).T@(np.sign(q)*w[:,None])
        alignment=np.sign(d)*basis
        signal=alignment.mean(axis=1)
        norm=d/np.maximum(np.sqrt((d*d).mean(0)),1e-10)
        amp=abs(norm.mean(1))
        confidence=np.abs(np.sign(d).mean(1))
        slot=np.searchsorted(unique,p)
        k=cov[np.ix_(slot,slot)]
        weights={PRIMARY:1+signal,'sign_alignment_alone':np.exp(3*signal),
            'amplitude_bonus':1+amp/(1+amp),'concordance_bonus':1+confidence,'sign_bonus_half':1+signal/2}
        weights.update({f'teacher_{h}':1+alignment[:,h] for h in range(3)})
        for label,v in weights.items():
            greedy,final=ordered(k,bb[p],np.maximum(v,.01))
            if label==PRIMARY:out.setdefault('no_exchange',[]).append(p[greedy])
            out.setdefault(label,[]).append(p[final])
    return {label:np.stack(z) for label,z in out.items()}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--threads',type=int,default=1)
    a=p.parse_args()
    bench.run(a.out,PLAN,build,PRIMARY,a.threads,module=Path(__file__))
