"""Dimensionless binary minimax recommendation and diagnostics on supplied arrays."""
import numpy as np
from scipy.special import stdtr


def contrast_probability(margin, residual, energy, n, rule):
    """Return left-option probabilities for a batch of contrasts.

    margin is signed, residual contains squared lengths, and energy
    is squared norm of the minimum interpolant of the common observations.
    All arrays use the same feature metric, with reference errors augmented.
    """
    m, v, b=np.broadcast_arrays(*[np.array(a,dtype=float) for a in (margin,residual,energy)])
    if (not all(np.isfinite(a).all() for a in (m,v,b)) or
            v.min() < -1.e-9 or b.min()<0 or n<1):
        raise ValueError('invalid geometry')
    if rule=='hard':
        return .5+.5*np.where(abs(m)>1.e-7,np.sign(m),0.)
    if rule=='uniform':
        return np.full_like(m,.5)
    if np.any((b==0)&(abs(m)>1.e-10)):
        raise ValueError('inconsistent zero transcript')
    m=np.where(b>0,m,0.)
    # Multiplying both A and d by sqrt(energy) avoids tiny denominators.
    d=np.sqrt(np.maximum(v,0.)*b)
    a=np.hypot(m,d)
    if rule=='minimax':
        # (A-d)/(A+d) evaluated by rationalizing the numerator.
        bias=np.divide(m,a+d,out=np.zeros_like(m),where=(a+d)>0)
        return .5+.5*bias*np.abs(bias)
    if rule=='student':
        z=np.divide(np.sqrt(n)*m,d,out=np.zeros_like(m),where=d>0)
        return np.where(d>0,stdtr(n,z),.5+.5*np.sign(m))
    raise ValueError(rule)


def probabilities(gram, order, y, menus, ridge=.25):
    """Read measured contrasts and unlabelled query indices only. All prefixes.

    For menus of size >2 the soft rules draw an unordered pair uniformly,
    then choose within it. 'hard' is the original global argmax.
    """
    menus=list(menus)
    q=np.concatenate(menus)
    starts=np.cumsum([0]+list(map(len,menus)))[:-1]
    sizes=np.array(list(map(len,menus)))
    i,j=np.triu_indices(int(sizes.max()),1)
    keep=j[None,:]<sizes[:,None]
    a,b=[(starts[:,None]+side)[keep] for side in (i,j)]
    if len(np.unique(q))!=len(q) or min(sizes)<2 or np.intersect1d(order,q).size:
        raise ValueError('menu positions must be disjoint')
    if len(order)!=len(y) or ridge<=0:
        raise ValueError('invalid observations')
    left,right=order.T
    rows=np.r_[left,right,q]
    z=gram[np.ix_(rows,left)]-gram[np.ix_(rows,right)]
    n=len(order)
    r=z[:n]-z[n:2*n]+ridge*np.eye(n)
    # Ordered Cholesky whitening reuses each update in later budgets.
    chol=np.linalg.cholesky(r)
    u=np.linalg.solve(chol,y)
    w=np.linalg.solve(chol,z[2*n:].T).T
    scores=np.cumsum(w*u[None,:],axis=1)
    marker=np.repeat(np.arange(len(menus)),sizes)
    best=np.abs(scores-np.maximum.reduceat(scores,starts,axis=0)[marker])<=1.e-7
    hard=best/np.add.reduceat(best,starts,axis=0)[marker]
    proj=np.cumsum((w[a]-w[b])**2,axis=1)
    full=gram[q[a],q[a]]+gram[q[b],q[b]]-2*gram[q[a],q[b]]
    v=full[:,None]-proj
    m=scores[a]-scores[b]
    energy=np.cumsum(u*u)
    res={'hard':hard,'uniform':np.broadcast_to((1./sizes[marker])[:,None],hard.shape)}
    for key in ['minimax','student']:
        pp=contrast_probability(m,v,energy,n,key) if key=='minimax' else np.column_stack(
             [contrast_probability(m[:,l],v[:,l],energy[l],l+1,key) for l in range(n)])
        probs=np.zeros_like(hard)
        np.add.at(probs,a,pp)
        np.add.at(probs,b,1.-pp)
        den=sizes[marker]*(sizes[marker]-1)/2
        res[key]=probs/den[:,None]
    for p in res.values():
        assert np.all(np.abs(np.add.reduceat(p,starts,axis=0)-1.)<1.e-10) and np.min(p)>=0
    return q,starts,res,dict(energy=energy,margin=m,residual=v,full=full,left=a,right=b)


def views(g,state,nh):
    """Fixed representations with selection based only on historical losses."""
    norm=np.linalg.norm(nh,axis=1,keepdims=True)
    z=nh/np.maximum(norm,1.e-12)
    shell=z@z.T
    yield 'fingerprint',g
    yield 'state',state
    yield 'shell',shell
    yield 'two_view',(g+state)/2
    yield 'three_view',(g+state+shell)/3


def summarize(truth,starts,probs):
    counts=np.diff(np.r_[starts,len(truth)])
    loss=np.repeat(np.maximum.reduceat(truth,starts),counts)-truth
    return {r:(np.add.reduceat(p*loss[:,None],starts,axis=0),
               np.add.reduceat(p*(loss[:,None]<=1.e-7),starts,axis=0)) for r,p in probs.items()}
