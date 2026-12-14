"""Exact prefix optimisation in small partition-constrained reference pools."""
from itertools import combinations,permutations
import numpy as np

def solve(r,groups,k,*,positive,bonus,alpha):
    """Two joint dynamic programs, volume and aligned utility. No response input."""
    n=len(groups)
    if not (1<=k<=len(np.unique(groups))<=n<=20):raise ValueError('Small feasible pool required')
    if not (r.shape==positive.shape==(n,n) and bonus.shape==(n,)):raise ValueError('shape')
    if not 0<=alpha<=1:raise ValueError('coefficient')
    np.linalg.cholesky(r)
    bit=1<<np.arange(n,dtype=np.int64)
    best=np.full((2,1<<n),-np.inf)
    prev=np.full((2,1<<n),-1,dtype=np.int8)
    best[:,0]=0
    _,bb=np.unique(groups,return_inverse=True)
    visits=0
    single=[]
    for size in range(1,k+1):
        j=np.fromiter((z for s in combinations(range(n),size) for z in s),dtype=np.int16).reshape(-1,size)
        ok=np.all(np.diff(np.sort(bb[j],axis=1),axis=1)>0,axis=1)
        masks=[]
        single.append((None,-np.inf))
        for block in np.array_split(j[ok],max(1,(int(ok.sum())+4095)//4096)):
            mask=bit[block].sum(axis=1)
            parent=mask[:,None]^bit[block]
            masks.append(mask)
            visits+=len(mask)
            ix=(block[:,:,None],block[:,None,:])
            mat=r[ix]
            volume=np.linalg.slogdet(mat)[1]
            u=volume.argmax()
            if volume[u]>single[-1][1]:single[-1]=(block[u].copy(),volume[u])
            extra=np.trace(np.linalg.solve(mat,positive[ix]),axis1=1,axis2=2)
            utility=(1-alpha)*(volume+extra)+alpha*bonus[block].sum(axis=1)
            for h,f in enumerate((volume,utility)):
                prior=best[h,parent]
                last=prior.argmax(axis=1)
                prev[h,mask]=block[np.arange(len(mask)),last]
                best[h,mask]=prior[np.arange(len(mask)),last]+f
    options=np.concatenate(masks)
    schedules=[]
    for h in (0,1):
        mask=options[best[h,options].argmax()]
        value=best[h,mask]/k
        seq=[]
        while mask:
            last=prev[h,mask]
            assert last>=0
            seq.append(last)
            mask^=bit[last]
        order=np.asarray(seq[::-1],int)
        assert len(order)==k and len(set(np.asarray(groups)[order]))==k
        schedules.append((order,value))
    return schedules,visits,single

def objective(r,positive,bonus,alpha,order):
    u=[]
    for size in range(1,len(order)+1):
        j=order[:size]
        ix=np.ix_(j,j)
        mat=r[ix]
        d=np.linalg.slogdet(mat)[1]
        u.append((d,(1-alpha)*(d+np.trace(np.linalg.solve(mat,positive[ix])))+alpha*bonus[j].sum()))
    return np.mean(u,axis=0)

def self_test():
    rng=np.random.default_rng(125)
    for a in [0.,.38,1.]:
        z=rng.normal(size=(7,6))
        h=rng.normal(size=(7,4))
        r=z@z.T+.25*np.eye(7)
        p=h@h.T
        b=rng.uniform(size=7)
        groups=np.array([0,1,1,2,3,4,4])
        for k in [1,3,5]:
            trials=[objective(r,p,b,a,np.array(j)) for j in permutations(range(7),k) if len(set(groups[list(j)]))==k]
            exact,_,single=solve(r,groups,k,positive=p,bonus=b,alpha=a)
            np.testing.assert_allclose([v for o,v in exact],np.max(trials,axis=0),atol=1e-10,rtol=0)
            for h,(o,v) in enumerate(exact):
                assert abs(objective(r,p,b,a,o)[h]-v)<1e-10
            direct=max(np.linalg.slogdet(r[np.ix_(u,u)])[1] for u in combinations(range(7),k) if len(set(groups[list(u)]))==k)
            assert abs(single[-1][-1]-direct)<1e-10
    print('Exact nested schedules and single-budget volumes match exhaustive search in nine tests.')
if __name__=='__main__':self_test()
