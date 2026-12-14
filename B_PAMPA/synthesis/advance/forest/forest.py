"""Exact one-sided moment design. Integers in, integer dual certificates out."""
from itertools import combinations
from functools import lru_cache
import numpy as np
from scipy.special import ndtr

def ceiling(mu,sim,sigma):
    mu=np.asarray(mu,dtype=float)
    dif=mu[None,:]-mu[:,None]
    sd=sigma*np.sqrt(2*(1-.75*sim))
    z=dif/sd
    v=sd*np.exp(-.5*z*z)/np.sqrt(2*np.pi)+dif*ndtr(z)
    np.fill_diagonal(v,0)
    return np.ceil(np.maximum(0,v)*1e9).astype('int64')

def dual(b):
    """Raise source components. All roots are eligible."""
    b=np.asarray(b,dtype=np.int64)
    n=len(b);assert b.shape==(n,n) and b.min()>=0
    residual=b.copy(); masks=[];weights=[]
    for iteration in range(n*n+1):
        walk=residual==0
        np.fill_diagonal(walk,True)
        for j in range(n):
            walk |= walk[:, j, None] & walk[None, j, :]
        if walk.all():break
        for i in range(n):
            subset=walk[i]&walk[:,i]
            if np.all(walk[:,i]==subset):break
        assert not subset.all() and np.all(walk[:,i]==subset)
        cut=(~subset[:,None])&subset[None,:]
        step=int(residual[cut].min())
        assert step>0
        masks.append(sum(1<<int(k) for k in np.flatnonzero(subset)))
        weights.append(step)
        residual[cut]-=step
    else:raise AssertionError('no progress')
    assert all((a&d) in (0,a,d) for a,d in combinations(masks,2))
    return list(zip(masks,weights))

def risk(cuts,asked):
    bit=1+sum(1<<int(i) for i in set(asked) if i)
    return sum(w for m,w in cuts if not m&bit)

def schedules(cert,n):
    """Greedy weighted paths on a laminar family. The unmeasured fallback is free."""
    picked=[0]
    output={0:(0,[])}; total=risk(cert,[])
    for size in range(2,n+1):
        lower,j=min((risk(cert,picked+[i]),i) for i in range(1,n) if i not in picked)
        picked.append(j)
        output[size]=(total-lower,sorted(picked))
    return output

def pack(cases,cap):
    """Maximize integer upper-risk reduction at exact spend. Works for large G."""
    inf=-2**61
    f=np.full(cap+1,inf,'int64');f[0]=0
    hist=np.zeros((len(cases),cap+1),dtype=np.int16)
    for j,opts in enumerate(cases):
        best=np.full_like(f,inf)
        for k,(v,_) in sorted(opts.items()):
            if k>cap:continue
            nxt=f[:cap+1-k]+v
            rows=(nxt>best[k:])&(f[:cap+1-k]!=inf)
            best[k:][rows]=nxt[rows]
            hist[j,k:][rows]=k
        f=best
    if f[cap]==inf:return None
    cost=cap;out=[]
    for j in range(len(cases)-1,-1,-1):
        k=int(hist[j,cost]);out.append(cases[j][k][1]);cost-=k
    out=out[::-1]
    assert cost==0 and sum(c[len(q)][0] for c,q in zip(cases,out))==int(f[cap])
    return out

def certify(b,cuts):
    """Check every subset and every directed cut load by an independent forest DP."""
    n=len(b)
    @lru_cache(None)
    def minimum(mask):
        if mask==(1<<n)-1:return 0
        return min(int(b[i,j])+minimum(mask|(1<<j)) for i in range(n) if mask>>i&1
                   for j in range(n) if not mask>>j&1)
    assert all(sum(w for m,w in cuts if (m>>j&1) and not (m>>i&1))<=b[i,j]
               for i in range(n) for j in range(n))
    opt=[float('inf')]*n
    for h in range(1,1<<n):
        cost=minimum(h);ix=h.bit_count()-1
        assert cost==sum(w for m,w in cuts if not m&h)
        if h&1:opt[ix]=min(opt[ix],cost)
    for k,(val,q) in schedules(cuts,n).items():
        assert opt[max(0,k-1)]==risk(cuts,q)==opt[0]-val
    return 2**n-1
