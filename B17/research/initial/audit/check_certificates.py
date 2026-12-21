"""
Independent certificate check. Rebuild forecast variates from inputs; no imported production code.
Construct complete expected-value table of every local option with a subset recurrence
then use independent recursion over budgets with explicit total costs.
"""
from collections import defaultdict
import math
import sys,json,csv
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.stats import qmc
from scipy.special import ndtri
from functools import cache
from threadpoolctl import threadpool_limits
root=Path(sys.argv[1])
S=1<<40; D=3; M=8192; scale=10**12

def check(kid):
    cert=json.loads((root/'frontier'/'certificate'/(kid+'.json')).read_text())
    doc=json.loads((root/'inputs'/(kid+'.json')).read_text())
    main=json.loads((root/'frozen'/(kid+'.json')).read_text())
    g=len(doc['targets'])
    assert g==cert['G'] and cert['regret_scale']==S and cert['odds_scale']==scale
    k=cert['k']
    cuts=np.array(cert['cuts_scaled'],dtype=np.int64)
    slopes=np.array(cert['slopes'],dtype=np.int64)
    assert set(slopes)<={1,3} and len(cuts)==len(slopes) and cuts[0]==0 and np.min(np.diff(cuts))>0
    assert cert['atom'] in (0,1)
    def penalty(t):
        y=(t>0)*(cert['atom']*S)
        for a,b,s in zip(cuts,np.r_[cuts[1:],1<<48],slopes):
            y+=np.maximum(np.minimum(b,t)-a,0)*s
        return y
    d=int(penalty(np.array([D*S],dtype=np.int64))[0])
    assert d==cert['scaled_cost_D']
    assert len(cert["mix"])==1 and cert["mix"][0]["weight"]==1
    sets=cert["mix"][0]["sets"]
    assert len(sets)==g and sum(map(len,sets))==2*g
    m=sum(1 not in a for a in sets)
    assert m==cert['omitted']==1
    v=defaultdict(int)
    v[0]-=k*m*M
    v[D*S]+=k*m*M
    costs=[]
    trend=[]
    robust=main['policies']['robust']
    assert len(robust)==1
    for i,(group,meas,rplan) in enumerate(zip(doc["targets"],sets,robust[0]['sets'])):
        n=len(group['ids']);mu=np.array(group['mu'])/doc['sigma']
        assert n>=3 and (len(meas)==0 or (len(meas)>=2 and 0 in meas and len(set(meas))==len(meas) and min(meas)>=0 and max(meas)<n))
        chol=np.linalg.cholesky(np.asarray(group['K'])*.75+np.eye(n)*.25)
        rand=qmc.Sobol(d=n,seed=741+i,scramble=True).random(M//2)
        draws=ndtri(rand.clip(1e-14,1-1e-14))@chol.T
        vals=np.vstack([mu+draws,mu-draws])
        short=(vals.max(axis=1,keepdims=True)-vals).T.copy()
        Y=np.maximum((S*short).astype(np.int64),short>0)
        first=np.minimum(Y[0],Y[1])
        second=np.min(Y[meas or [0]],axis=0)
        if meas!=[0,1]:
            for a,b in zip(first.tolist(),second.tolist()):
                v[a]-=scale
                v[b]+=scale
        # paired nominal policy contrast using sorted empirical quantiles, smooth on same rows.
        trend.append(np.column_stack([np.minimum(short[0],short[1]),short[rplan or [0]].min(axis=0)]))
        Z=penalty(Y)
        assert Z.max()<2**49
        bsum=int(np.minimum(Z[0],Z[1]).sum())
        sums={0:Z[0]}
        profits={0:scale*(bsum-int(Z[0].sum()))-k*M*d}
        for j in range(1,n):
            for a,arr in list(sums.items()):
                h=a|(1<<(j-1))
                sums[h]=np.minimum(arr,Z[j])
                c=1+h.bit_count()
                prof=scale*(bsum-int(sums[h].sum()))-(1-(h&1))*k*M*d
                profits[c]=max(profits.get(c,prof),prof)
        costs.append(profits)
    @cache
    def solve(i,t):
        if not i:return 0 if not t else -10**80
        return max(pr+solve(i-1,t-c) for c,pr in costs[i-1].items() if c<=t)
    T=solve(g,g*2)
    assert T==cert['integer_DP_residual'],(kid,T,cert['integer_DP_residual'])
    acc=0
    margin=S*min(0,v[0])
    for t,qty in sorted(v.items()):
        if t:
            margin+=min(acc,3*acc)*(t-last)
        last=t
        acc+=qty
    assert acc==0
    num=6*g*M*scale
    assert margin>num
    lo=Fraction(k,scale)
    hi=lo+Fraction(T+num,scale*M*d)
    assert Fraction(cert['eps_lower'])<=lo/(1+lo)<=hi/(1+hi)<=Fraction(cert['eps_upper'])
    T=np.sort(np.vstack(trend),axis=0)
    C=(T[:,1]==0).mean()-(T[:,0]==0).mean()
    dif=T[:,0]-T[:,1]
    f=min(0,C)+np.minimum(dif,3*dif).mean()
    assert abs(f-main['certificates']['robust']['lower'])<1e-12
    print(kid,float(lo/(1+lo)),float(hi/(1+hi)),round(f,9),flush=True)
with threadpool_limits(limits=1):
    for path in sorted((root/'inputs').glob('*.json')):check(path.stem)
