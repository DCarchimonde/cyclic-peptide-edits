"""B86. Multi-budget optimization on a finite set of contrast measurements.

No response tables or study-specific identifiers are arguments to the search.
"""
from functools import lru_cache
from itertools import combinations, permutations
import math
import numpy as np

import coverage_challenge as split

REPORTS = ("search_checks.json",)
K, WIDTH, RIDGE = 8, 12, .25
CHUNK = 96


def score_projection(num,var):
    if np.min(var)<-1e-8:
        raise ArithmeticError("Negative projection variance")
    return np.divide(num, np.sqrt(np.maximum(var,0.)),out=np.zeros_like(num),where=var>1.e-24)


def values(r,c,b,w,sets,bonus=None):
    """Score each unordered prefix once. b carries learned signed first moments."""
    sets = np.asarray(sets,dtype=int)
    result = np.empty(len(sets))
    for j in range(0,len(sets),CHUNK):
        s = sets[j:j+CHUNK]
        g = r[s[:,:,None],s[:,None,:]]
        if bonus is not None:
            sign,val = np.linalg.slogdet(g)
            if (sign<=0).any():
                raise ArithmeticError("Nonpositive determinant")
            v = val + bonus[s].sum(axis=1)
        else:
            cross = c.T[s]
            coef = np.linalg.solve(g,np.broadcast_to(np.eye(s.shape[1]),g.shape)) @ cross
            num = np.einsum("sij,sij->sj",coef,b.T[s])
            var = np.einsum("sij,sij->sj",coef,cross)
            v = score_projection(num,var)@w
        result[j:j+len(s)] = v
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite objective")
    return result


def direct(r,c,b,w,subset,bonus=None):
    ix = np.asarray(subset,int)
    rr = r[np.ix_(ix,ix)]
    if bonus is not None:
        return float(np.linalg.slogdet(rr)[1]+bonus[ix].sum())
    coef = np.linalg.solve(rr,c[:,ix].T).T
    return float(w@score_projection((coef*b[:,ix]).sum(axis=1),((coef@rr)*coef).sum(axis=1)))


def additions(r,c,b,w,chosen,cand,bonus=None):
    """Rank-one update for evaluating every available next purchase."""
    a = np.asarray(chosen,dtype=int)
    if len(a):
        g = r[np.ix_(a,a)]
        cross = r[np.ix_(a,cand)]
        solve = np.linalg.solve(g,np.eye(len(a)))
        p = solve@cross
        denom = r[cand,cand]-np.sum(cross*p,axis=0)
    else:
        denom = r[cand,cand]
        p = np.empty((0,len(cand)))
    if np.min(denom)<=0:
        raise ValueError("Invalid conditional variance")
    if bonus is not None:
        return np.log(denom)+bonus[cand]
    coef = c[:,a]@solve if len(a) else np.empty((len(c),0))
    z = c[:,cand]-c[:,a]@p
    v0 = np.sum(coef*c[:,a],axis=1)[:,None]
    n0 = np.sum(coef*b[:,a],axis=1)[:,None]
    return w @ score_projection(n0+z*(b[:,cand]-b[:,a]@p)/denom, v0+z*z/denom)


def greedy(r,c,b,w,bb,bonus=None):
    selected = []
    for _ in range(K):
        cand = np.flatnonzero(~np.isin(bb,bb[np.asarray(selected,dtype=int)]))
        value = additions(r,c,b,w,selected,cand,bonus)
        if not np.isfinite(value).all():
            raise ValueError("Bad marginal score")
        selected.append(int(cand[np.argmax(value)]))
    return np.asarray(selected,dtype=int)


@lru_cache(maxsize=24)
def levels(m,k):
    """Map subsets to integer masks and all possible predecessors, in fixed order."""
    out = []
    for level in range(1,k+1):
        take = np.array(list(combinations(range(m),level)),dtype=np.int32)
        bits = 1 << take
        masks = bits.sum(axis=1,dtype=np.int32)
        out.append((take,masks,masks[:,None]-bits))
    return out


def optimize(r,c,b,w,bb,short,k=K,bonus=None):
    """Exact additive-prefix dynamic program within the supplied shortlist."""
    m = len(short)
    if m>16 or len(set(short))!=m or len(set(bb[short]))<k:
        raise ValueError("Invalid search pool")
    best = np.full(1<<m,-np.inf)
    last = np.full(1<<m,-1,dtype=np.int32)
    best[0] = 0.
    count = 0
    _,codes = np.unique(bb[short],return_inverse=True)
    for take,mask,prev in levels(m,k):
        if np.unique(codes).size<m:
            ok = np.all(np.diff(np.sort(codes[take],axis=1),axis=1)!=0,axis=1)
            take,mask,prev = take[ok],mask[ok],prev[ok]
        cost = values(r,c,b,w,short[take],bonus)
        count += len(cost)
        candidates = best[prev]
        which = np.argmax(candidates,axis=1)
        rows = np.arange(len(cost))
        best[mask] = cost + candidates[rows,which]
        last[mask] = take[rows,which]
    j = int(mask[np.argmax(best[mask])])
    optimum = float(best[j]/k)
    order = []
    while j:
        t = int(last[j])
        if t<0:
            raise ValueError("Broken DP predecessor")
        order.append(short[t])
        j ^= 1<<t
    order = np.asarray(order[::-1],dtype=int)
    if len(order)!=k or len(set(bb[order]))!=k:
        raise ValueError("Incomplete chain")
    err = abs(np.mean([direct(r,c,b,w,order[:i],bonus) for i in range(1,k+1)])-optimum)
    if not np.isfinite(optimum) or err>1.e-8:
        raise ArithmeticError("Direct DP check failed")
    return order,dict(shortlist=m,states=count,value=optimum,check=float(err))


def design(r,c,b,w,bb,anchors,bonus=None):
    """Keep both original schedules feasible. Fill open positions from the full pool."""
    initial = greedy(r,c,b,w,bb,bonus)
    locked = list(dict.fromkeys(anchors.ravel().tolist()))
    # Extend the greedy list by one-step merit to fill spare places if it overlaps.
    ranked = np.argsort(-additions(r,c,b,w,[],np.arange(len(bb)),bonus),kind="stable")
    options = list(dict.fromkeys(locked+initial.tolist()+ranked.tolist()))
    short = np.array(options[:max(WIDTH,len(locked))],dtype=int)
    winner,stats = optimize(r,c,b,w,bb,short,bonus=bonus)
    anchor_values = [np.mean([direct(r,c,b,w,x[:i],bonus) for i in range(1,K+1)]) for x in anchors]
    delta = float(stats["value"]-max(anchor_values))
    if delta < -1.e-8:
        raise ArithmeticError("DP lost to a feasible order under its own objective")
    stats["model_gain"] = delta
    return winner,initial,stats,short


def main(out,threads):
    rng = np.random.default_rng(86011)
    x = rng.normal(size=(7,6))
    r = x@x.T+np.eye(7)*RIDGE
    c = rng.normal(size=(13,6))@x.T
    b = rng.normal(size=c.shape)
    w = np.full(len(c),1./len(c))
    bb = np.array([0,0,1,2,3,4,4])
    short = np.arange(7)
    tests = {}
    for key,bonus in (("signed",None),("determinant",np.zeros(7)),("weighted",rng.normal(size=7))):
        order,z = optimize(r,c,b,w,bb,short,k=4,bonus=bonus)
        truth = max(np.mean([direct(r,c,b,w,x[:k],bonus) for k in range(1,5)])
                    for x in permutations(short,4) if len(set(bb[list(x)]))==4)
        tests[key+"_exhaustive"] = bool(abs(truth-z["value"])<1.e-8)
        tests[key+"_disjoint"] = len(set(bb[order]))==4
        cand = np.arange(3,7)
        pred = additions(r,c,b,w,[0,2],cand,bonus)
        vals = np.array([direct(r,c,b,w,[0,2,j],bonus) for j in cand])
        tests[key+"_rank_one"] = bool(np.allclose(vals-vals[0],pred-pred[0],atol=1.e-9,rtol=0))
    flip = rng.choice([-1,1],size=7)
    tests["orientation"] = bool(abs(direct(r,c,b,w,order)-direct(
        r*flip[:,None]*flip,c*flip,b*flip,w,order))<1.e-9)
    tests["zero"] = direct(r,c*0,b,w,order)==0.
    tests["one_pair"] = bool(abs(direct(r,c,b,w,[2])-w@(np.sign(c[:,2])*b[:,2])/math.sqrt(r[2,2]))<1.e-9)
    result = dict(status="OK" if all(tests.values()) else "REVIEW",passed=sum(tests.values()),checks=len(tests))
    split.write(out/REPORTS[0],dict(**result,tests=tests,seed=86011,width=WIDTH))
    print("B_TRANSPORT_SEARCH_{status} checks={passed}/{checks}".format(**result),flush=True)
    return result
