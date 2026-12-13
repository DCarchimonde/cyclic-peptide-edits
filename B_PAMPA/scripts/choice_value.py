"""B54. Fixed-decoder Gaussian decision value for batch reference measurement.

Only structural covariance matrices enter this module. All identities and
constraints are supplied by the caller. See CHOICE_DESIGN.md for the objective.
"""
from dataclasses import dataclass
from itertools import combinations

import numpy as np

WORLDS = ("full","change_parent","site_parent")
EPS = 1.e-12


@dataclass(frozen=True)
class World:
    r: np.ndarray       # covariance of noisy binary observations
    c: np.ndarray       # covariance of latent query contrasts with those observations
    scale: float        # sum of weighted prior SDs for comparable opportunity units


def make_world(r,c,qvar,weight,ridge):
    scale = float(weight @ np.sqrt(np.maximum(qvar,0.)))
    if (ridge<=0 or not np.isfinite(scale) or np.min(qvar)<-1e-8 or
            not np.isfinite(c).all() or not np.allclose(r,r.T,rtol=0,atol=1e-8)):
        raise ValueError("Invalid contrast kernel")
    return World(r + np.eye(len(r))*ridge, c, scale)


def prepare(grams, left, sizes, ridge=.25):
    """Build tiny design instances from structural views and global row indices.

    left contains first rows of eligible binary donors. sizes holds pairs of
    (first row, menu length) for the target parents. The reference decision
    samples a triple uniformly from a 4+ menu. Scoring still uses the full menu.
    """
    u,v,w = [],[],[]
    for start,n in sizes:
        if n<2:
            raise ValueError("Single-option target")
        for i,j in combinations(range(start,start+n),2):
            u.append(i)
            v.append(j)
            # Binary exact utility, or exact expected utility of a uniform triple.
            w.append(1. if n==2 else 3./(n*(n-1)))
    u,v = np.array(u,dtype=int),np.array(v,dtype=int)
    weights = np.asarray(w,float)/len(sizes)
    left = np.asarray(left,dtype=int)
    views = []
    for name in WORLDS:
        g = grams[name]
        h = g[:,left]-g[:,left+1]
        views.append(make_world(h[left]-h[left+1],h[u]-h[v],g[u,u]+g[v,v]-2*g[u,v],weights,ridge))
    return tuple(views),weights


def normalized(numer,var,weights,scale):
    # If the decoder is identically tied, each option receives equal credit.
    if np.min(var)<-1.e-8:
        raise ArithmeticError("Negative score variance")
    sd = np.sqrt(np.maximum(var,0.))
    per_pair = np.divide(numer,sd,out=np.zeros_like(numer),where=sd>EPS)
    if scale<=EPS:
        return np.zeros_like(weights @ per_pair)
    ans = (weights @ per_pair)/scale
    if not np.isfinite(ans).all() or np.any(np.abs(ans)>1+1.e-7):
        raise ArithmeticError("Invalid fraction of the pair/triple oracle")
    return ans


def exact(views, weights, chosen):
    """Recompute directly using a separate matrix solve for the entire set."""
    idx = np.asarray(chosen,dtype=int)
    ix = np.ix_(idx,idx)
    if not len(idx):
        return np.zeros(len(views))
    a = np.linalg.solve(views[0].r[ix],views[0].c[:,idx].T).T
    return np.array([normalized(np.sum(a*m.c[:,idx],axis=1),
                                np.sum((a@m.r[ix])*a,axis=1),weights,m.scale) for m in views])


def additions(views, weights, chosen, candidates, *, matched=False, volume=False):
    """Score ALL one-pair extensions, without one solve per candidate.

    Under the deployment model innovation t_j = y_j - p_j^T y_S. Under an
    alternative model t_j can be correlated with y_S. Keep this covariance
    in the second moment of each predicted query difference.
    """
    i = np.asarray(chosen,dtype=int)
    j = np.asarray(candidates,dtype=int)
    ii,ij = np.ix_(i,i),np.ix_(i,j)
    d = views[0]
    if len(i):
        p = np.linalg.solve(d.r[ii],d.r[ij])
        schur = d.r[j,j] - np.sum(p*d.r[ij],axis=0)
    else:
        p = np.empty((0,len(j)))
        schur = d.r[j,j]
    if np.min(schur)<=0:
        raise ArithmeticError("Nonpositive Schur complement")
    if volume:
        # Constants shared across candidates are omitted.
        return np.log(schur)
    a = np.linalg.solve(d.r[ii],d.c[:,i].T).T if len(i) else np.empty((len(weights),0))
    b = (d.c[:,j]-d.c[:,i]@p)/schur
    old = np.sum(a*d.c[:,i],axis=1)[:,None]
    captured = old + b*b*schur
    value = normalized(captured,captured,weights,d.scale)
    if matched:
        return value
    for m in views[1:]:
        residual = m.r[ij]-m.r[ii]@p
        innovation = m.r[j,j]-np.sum(p*(m.r[ij]+residual),axis=0)
        num = (np.sum(a*m.c[:,i],axis=1)[:,None] + b*(m.c[:,j]-m.c[:,i]@p))
        var = (np.sum((a@m.r[ii])*a,axis=1)[:,None] + 2*b*(a@residual) + b*b*innovation)
        value = np.minimum(value,normalized(num,var,weights,m.scale))
    return value


def greedy(views,weights,backbones,k,matched=False):
    available = np.ones(len(backbones),bool)
    selected = []
    for _ in range(k):
        cand = np.flatnonzero(available)
        if not len(cand):
            raise ValueError("Insufficient disjoint backbones")
        z = additions(views,weights,selected,cand,matched=matched)
        pick = int(cand[np.argmax(z)])
        selected.append(pick)
        available[backbones==backbones[pick]] = False
    return np.array(selected,dtype=int)


def objective(views,weights,order,volume):
    val = 0.
    for n in range(1,len(order)+1):
        ids = order[:n]
        if volume:
            val += np.linalg.slogdet(views[0].r[np.ix_(ids,ids)])[1]
        else:
            val += np.min(exact(views,weights,ids))
    return val/len(order)


def exchange(views,weights,backbones,order,volume=False):
    """Single forward coordinate pass over a nested schedule, equal for both arms."""
    improved = np.asarray(order,dtype=int).copy()
    initial = objective(views,weights,improved,volume)
    for t in range(len(improved)):
        remain = np.delete(improved,t)
        cand = np.flatnonzero(~np.isin(backbones,backbones[remain]))
        total = np.zeros(len(cand))
        for n in range(t+1,len(improved)+1):
            total += additions(views,weights,remain[:n-1],cand,volume=volume)
        old = int(np.flatnonzero(cand==improved[t]).item())
        win = int(total.argmax())
        if total[win]>total[old]+1.e-10:
            improved[t] = cand[win]
    last = objective(views,weights,improved,volume)
    if last<initial-1.e-8 or len(set(backbones[improved]))!=len(order):
        raise ArithmeticError("Exchange failed direct objective or backbone check")
    return improved,float(last-initial)

