"""A finite panel policy. Target responses enter only through ask(index)."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'bounds'))
from transfer import stress
from scipy.special import ndtr,softmax
from scipy.spatial.distance import pdist,squareform
import numpy as np
from math import comb

def choose(x,used):
    a=np.round(x,12)
    a[list(used)]=-np.inf
    return int(a.argmax())

def finish(x,p,prefix,cost):
    """Expected maximum under the joint historical distribution."""
    taken=list(prefix)
    current=x[:,taken].max(1) if taken else np.full(len(x),-np.inf)
    for _ in range(cost):
        j=choose(p@np.maximum(current[:,None],x),taken)
        taken.append(j)
        current=np.maximum(current,x[:,j])
    return taken[len(prefix):]

def forest(x,p,k):
    # q[i,j] = E min(X_i,X_j). The maximum bottleneck closure uses exact moments.
    mu=p@x
    q=(mu[:,None]+mu[None,:]-squareform(pdist((x*p[:,None]).T,'cityblock')))/2
    for i in range(len(mu)):
        q=np.maximum(q,np.minimum(q[:,i,None],q[None,i,:]))
    s=[choose(mu,[])]
    for _ in range(1,k):s.append(choose(mu-q[:,s].max(1),s))
    return s

def recourse(x,p,batch,radius):
    """Build full split tree and training-policy values before seeing any new reading."""
    def split(z,w,old,prev):
        if not old:return None,z[:,prev].max(1)
        j=old[0];head=prev+[j];rem=old[1:]
        pivot=float(w@z[:,j]);L=z[:,j]<=pivot
        if not rem or min(L.sum(),(~L).sum())<6:
            return (tuple(old),None),z[:,prev+old].max(1)
        node=[];fitted=np.empty(len(z))
        for bit in [L,~L]:
            y=z[bit];r=w[bit]/w[bit].sum()
            alt=finish(y,r,head,len(rem))
            d=y[:,head+alt].max(1)-y[:,head+rem].max(1)
            ok=stress(d,r,radius=radius)['lower']>1.e-10
            t,val=split(y,r,alt if ok else rem,head)
            node.append(t);fitted[bit]=val
        return (j,pivot,*node),fitted
    tree,val=split(x,p,list(batch),[])
    d=val-x[:,batch].max(1)
    summary=stress(d,p)
    assert summary['nominal']>=-1e-8
    return tree,dict(nominal=summary['nominal'],in_support=summary['lower'],
                     wider=stress(d,p,floor=-20.)['lower'])

def follow(tree,ask):
    while len(tree)>2:
        j,b,l,r=tree
        tree=l if ask(j)<=b else r
    for j in tree[0]:ask(j)

def gaussian(x,p,k,ask):
    m=p@x
    cov=((x-m).T*p)@(x-m)
    c=.9*cov+.1*np.diag(np.diag(cov))+1e-8*np.eye(len(m))
    paid=[];v=-np.inf
    for i in range(k):
        if not paid:j=choose(m,paid)
        else:
            diff=m-v
            s=np.sqrt(np.maximum(1.e-16,c.diagonal()))
            j=choose(diff*ndtr(diff/s)+s*np.exp(-.5*(diff/s)**2)/np.sqrt(2*np.pi),paid)
        y=ask(j);paid.append(j)
        v=max(v,y)
        a=c[:,j]/c[j,j];m=m+a*(y-m[j]);c=c-np.outer(a,c[j])

def continuous(x,p,k,ask):
    """Gaussian kernel reweighting of historical profiles after each new response."""
    w=np.log(p);used=[];v=-np.inf
    for _ in range(k):
        j=choose(softmax(w)@np.maximum(x,v),used)
        used.append(j)
        y=ask(j);v=max(v,y)
        h=max(np.std(x[:,j]),.1)
        w-=.5*((y-x[:,j])/h)**2

def uniform(y,k):
    u=np.sort(y);n=len(y);p=np.array([comb(i,k-1)/comb(n,k) for i in range(n)])
    return float(p@(max(u)-u)),float(p[u==max(u)].sum())
