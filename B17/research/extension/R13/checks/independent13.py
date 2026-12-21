"""Independent checks for a prefix-allocation model. Run python independent13.py.

Usage:
    gain(base, plan, weights=None) -> least gain, in standardized units.
    optimal(groups, budget=None) -> (best total score, action indices).
    exhaustive(groups, budget=None) -> same, for tiny instances only.

Only NumPy is needed. This file is self-contained, with synthetic self-tests.
Rows correspond to groups, columns to equally probable draws. Observations
with a single score per group may be passed as one-dimensional arrays.
Prices multiply the two regrets of the same group *after* application of a
single loss function. Prices never change the denominator G times draws.
The common loss f(r) = h I(r>0) + integral_0^r s(t)dt permits 0 <= h <= 1
and independent, measurable slopes 1 <= s(t) <= 3. A fixed schedule and
fixed nonnegative prices are assumed. This is a finite-population calculation.
It says nothing about how the prices were estimated or future performance.
"""
import itertools
import math
import operator
import numpy as np


def _weighted_distance(a, b, w):
    """Monotone transport by quantile coupling with unnormalized positive mass.

    Each distribution has atoms at the sorted observations. In cumulative-mass
    coordinates, pair the two quantiles on every segment cut by either set of
    cumulative weights. This is the unnormalized one-dimensional W1 integral.
    """
    if not w.size:
        return 0.0
    if np.all(w == w[0]):
        return float(w[0]) * float(np.sum(np.abs(np.sort(a)-np.sort(b)), dtype=np.longdouble))
    ia = np.argsort(a, kind='stable')
    ib = np.argsort(b, kind='stable')
    ca = np.cumsum(w[ia], dtype=np.longdouble)
    cb = np.cumsum(w[ib], dtype=np.longdouble)
    # Make the mathematically identical final mass agree to machine precision.
    ca[-1] = cb[-1] = max(ca[-1], cb[-1])
    right = np.union1d(ca, cb)
    left = np.empty_like(right)
    left[0], left[1:] = 0, right[:-1]
    xa = a[ia[np.searchsorted(ca, right, side='left')]]
    xb = b[ib[np.searchsorted(cb, right, side='left')]]
    return float(np.sum((right-left)*np.abs(xa-xb), dtype=np.longdouble))


def gain(base, plan, weights=None):
    """Return min_f mean_{g,d} w_g [f(base_{g,d}) - f(plan_{g,d})].

    Proof. Let C be the weighted *plan minus base* cumulative difference, P,N
    its positive and negative areas. Its signed area is the weighted mean
    reduction M=P-N. Its absolute area is the monotone transport cost W=P+N
    with weights unnormalized except for division by the number of entries.
    The worst continuous contribution is P-3N=2M-W. The hit term contributes
    min(0,C(0)), as a tie at the optimum incurs no miss penalty. Conventional
    W1 between normalized probability laws would need multiplication by the
    average price. Zero-weight and exactly paired equal atoms may be dropped
    from both measures when computing the numerator.
    """
    b, a = np.asarray(base, dtype=float), np.asarray(plan, dtype=float)
    if b.shape != a.shape or b.ndim not in (1, 2) or not b.size:
        raise ValueError('Provide nonempty equal-shape arrays of one or two dimensions.')
    if not (np.isfinite(b).all() and np.isfinite(a).all()) or np.any(b<0) or np.any(a<0):
        raise ValueError('All regrets must be finite and nonnegative.')
    n = b.shape[0]
    w = np.ones(n) if weights is None else np.asarray(weights, dtype=float)
    if w.shape == (n,1):
        w = w[:,0]
    if w.shape != (n,) or not np.isfinite(w).all() or np.any(w<0):
        raise ValueError('Provide one finite nonnegative multiplier per group.')
    size = b.size
    w = np.repeat(w, size//n)
    b, a = b.ravel(), a.ravel()
    keep = (w>0) & (b!=a)
    w, b, a = w[keep], b[keep], a[keep]
    if not len(w):
        return 0.0
    hit = np.sum(w[a==0],dtype=np.longdouble)-np.sum(w[b==0],dtype=np.longdouble)
    linear = np.sum(w*(b-a), dtype=np.longdouble)
    distance = _weighted_distance(b,a,w)
    return float((2*linear-distance+min(0,hit))/size)


def _parse(groups, budget):
    cleaned = tuple(tuple((operator.index(cost), float(score))
                          for cost,score in g) for g in groups)
    cap = 2*len(cleaned) if budget is None else operator.index(budget)
    if cap<0 or not cleaned or any(not g for g in cleaned):
        raise ValueError('Empty action space or negative budget.')
    for g in cleaned:
        if any(c<0 or c==1 or not math.isfinite(s) for c,s in g):
            raise ValueError('Actions must cost 0 or at least 2, with finite scores.')
    return cleaned,cap


def optimal(groups, budget=None):
    """Sparse exact-spend DP. Scores are summed, with lexicographic tie breaks."""
    groups,cap = _parse(groups,budget)
    frontier = {0:(0.0,())}
    for g in groups:
        nxt = {}
        for used,(val,indices) in frontier.items():
            for i,(cost,score) in enumerate(g):
                new = used+cost
                if new>cap:
                    continue
                cand = val+score, indices+(i,)
                if (new not in nxt or cand[0]>nxt[new][0] or
                    (cand[0]==nxt[new][0] and cand[1]<nxt[new][1])):
                    nxt[new] = cand
        frontier = nxt
    if cap not in frontier:
        raise ValueError('No feasible list spends exactly the budget.')
    return frontier[cap]


def exhaustive(groups,budget=None):
    """Full enumeration of every feasible choice, for small validation cases."""
    groups,cap = _parse(groups,budget)
    best = None
    for idx in itertools.product(*(range(len(g)) for g in groups)):
        selected = [g[k] for g,k in zip(groups,idx)]
        if sum(c for c,s in selected)!=cap:
            continue
        value = sum(s for c,s in selected)
        if best is None or value>best[0]:
            best = (value,idx)
    if best is None:
        raise ValueError('No feasible list spends exactly the budget.')
    return best


def _vertex_min(b,a,w):
    """Exhaust the hit penalty and all slope endpoints for a tiny score table."""
    b,a = np.asarray(b),np.asarray(a)
    cuts = np.unique(np.r_[0,b.ravel(),a.ravel()])
    ib,ia = np.searchsorted(cuts,b),np.searchsorted(cuts,a)
    v = float('inf')
    for x in itertools.product((1,3),repeat=cuts.size-1):
        f = np.r_[0,np.cumsum(np.diff(cuts)*np.array(x))]
        for h in (0,1):
            y = f+h*(cuts>0)
            v = min(v,float(np.mean(w[:,None]*(y[ib]-y[ia]))))
    return v


def self_test():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    rng = np.random.default_rng(131224)
    # All 81 two-group single-draw ordered pairs, with 9 price vectors.
    count = 0
    for r in itertools.product(range(3),repeat=4):
        b,a = np.array(r[:2])[:,None],np.array(r[2:])[:,None]
        for p in itertools.product([0.,.5,2.],repeat=2):
            assert abs(gain(b,a,p)-_vertex_min(b,a,np.array(p)))<1e-12
            count+=1
    print('PASS exact penalty vertices, two groups:',count)
    for _ in range(250):
        n,m = int(rng.integers(1,6)),int(rng.integers(1,6))
        b,a = rng.choice([0.,.05,.5,1.,3.,8.],size=(2,n,m))
        p = rng.choice([0.,.01,.3,.67,1.,2.,50.],size=n)
        z = gain(b,a,p)
        assert abs(z-_vertex_min(b,a,p))<5e-12
        assert abs(gain(b,a,3*p)-3*z)<1e-11
        assert abs(gain(b,a)-_vertex_min(b,a,np.ones(n)))<5e-12
        assert abs(gain(b,a[:,::-1],p)-z)<5e-12
    print('PASS weighted and unweighted random penalty vertices, ties and atom:',250)
    total=0
    for n in range(1,6):
        for _ in range(75):
            sizes=rng.integers(3,9,size=n)
            groups=[[(j, int(rng.integers(-9,12))/8) for j in [0,*range(2,k+1)]] for k in sizes]
            a=optimal(groups)
            assert a==exhaustive(groups)
            costs=[g[i][0] for g,i in zip(groups,a[1])]
            assert sum(costs)==2*n and 2*costs.count(0)==sum(max(0,c-2) for c in costs)
            total+=1
    print('PASS exact-spend DP versus all prefix lists, groups of size 3 to 8:',total)
    bad = (lambda: optimal([[(0,0),(3,1)]]),lambda: optimal([[(1,0),(2,0)]]),
           lambda: gain([0],[1],[-1]),lambda: gain([0],[np.nan]),lambda: gain([1],[-1]),
           lambda: gain([1,0],[1]),lambda: gain([1],[0],[2,1]))
    for f in bad:
        try:
            f()
        except ValueError:
            continue
        raise AssertionError('Invalid input not rejected.')
    print('PASS malformed inputs and infeasible budgets:',len(bad))
    # Two groups. Read four instead of two in group 1, skip group 2.
    # Prices can give protection only in the weighted model.
    assert gain([2,0],[0,3],[4,1])==1.5 and gain([2,0],[0,3])==-1.5
    # Common vs independently adverse penalties lead to opposite conclusions.
    assert gain([2,0],[0,1])==0.5
    assert (gain([2],[0])+gain([0],[1]))/2==-1.0
    # A skip may save two reads that are given to two other groups. Here the
    # two expansions each add one hit, and the remaining skip loses one.
    # A feasible example with positive mean gain but negative least gain.
    assert gain([1,1,0],[0,0,1.5])==-1/6
    # Two skips and one six-read group can break even only at the adverse jump.
    assert abs(gain([0,0,5],[1,1,0]))<1e-12
    print('PASS counterexamples for weighting, shared loss, mean and hit penalty:',4)


if __name__=='__main__':
    self_test()
