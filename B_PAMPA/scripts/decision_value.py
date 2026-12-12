"""B_32. One-step knowledge gradient for a batch of site-selection decisions.

Use B_28's already disjoint acquisition pool. The working covariance is the
structural kernel, with RIDGE as noise variance on the purchased contrast.
These scales are design assumptions, not calibrated assay uncertainties.
Every prospective observation has equal cost, and every query parent has
equal weight regardless of its number of sites.
"""
import numpy as np
from scipy.special import ndtr

import query_design as query
import support_design as base

NBUY = 8
NORMALIZER = 1. / np.sqrt(2. * np.pi)


def _density(z):
    # +/- infinity is an interval endpoint with zero density.
    with np.errstate(over="ignore",under="ignore"):
        return NORMALIZER * np.exp(-.5 * z * z)


def _binary(a,b):
    """a[parent,site], b[parent,site,purchase]. Use the normal positive part."""
    gap = np.abs(a[:,0]-a[:,1])[:,None]
    scale = np.abs(b[:,0]-b[:,1])
    z = np.zeros_like(scale)
    with np.errstate(over="ignore"):
        np.divide(gap,scale,out=z,where=scale>0.)
    # The normal positive part beyond 40 is below double precision range.
    np.minimum(z,40.,out=z)
    return scale * (_density(z)-z*ndtr(-z))


def _envelope(a,b):
    """Integrate the upper envelope of affine lines exactly under a standard normal.

    For each line i, intersect the half-spaces (b_i-b_j)Z >= a_j-a_i
    against every j. Identical lines share the same value, so retain just
    the lowest site index for integration. Other ties have zero measure.
    """
    n = a.shape[1]
    j = np.arange(n)
    da = a[:,None,:,None]-a[:,:,None,None]
    db = b[:,:,None,:]-b[:,None,:,:]
    ties = (da==0.) & (j[:,None]>j[None,:])[None,:,:,None]
    blocked = np.any((db==0.) & ((da>0.) | ties),axis=2)
    cut = np.zeros_like(db)
    with np.errstate(over="ignore"):
        np.divide(da,db,out=cut,where=db!=0.)
    lo = np.max(np.where(db>0.,cut,-np.inf),axis=2)
    hi = np.min(np.where(db<0.,cut, np.inf),axis=2)
    inactive = blocked | (lo>=hi)
    lo[inactive] = hi[inactive] = 0.
    # Reflect positive intervals to avoid subtracting CDFs close to one.
    right = lo>=0.
    mass = ndtr(np.where(right,-lo,hi))-ndtr(np.where(right,-hi,lo))
    if not np.allclose(mass.sum(axis=1),1.,rtol=0.,atol=1e-10):
        raise ValueError("Knowledge-gradient envelope fails probability conservation")
    # Subtract the best current line. Its slope has expectation zero.
    best = a.argmax(axis=1)
    rows = np.arange(len(a))
    offset = (a-a[rows,best,None])[:,:,None]
    change = b-b[rows,best,:][:,None,:]
    return (offset*mass+change*(_density(lo)-_density(hi))).sum(axis=1)


def _gain(groups,mean,coef):
    # One standard-normal innovation per prospective purchase. Linearity
    # of expectation permits summing gains over parents sharing that innovation.
    result = np.zeros(coef.shape[1],dtype=float)
    parents = 0
    for n,index in groups:
        parents += len(index)
        # Bound the temporary parent x site x site x purchase arrays.
        chunk = max(1,500000//(n*n*coef.shape[1]))
        for start in range(0,len(index),chunk):
            loc = index[start:start+chunk]
            calc = _binary if n==2 else _envelope
            values = calc(mean[loc],coef[loc])
            if not np.isfinite(values).all() or values.min() < -1e-10:
                raise ValueError("Invalid expected maximum improvement")
            result += np.maximum(values,0.).sum(axis=0)
    return result/parents


def _order(menus,test,pool,gram,prior,observe,trace):
    test = np.asarray(test)
    pool = np.asarray(pool)
    sizes = menus["size"].to_numpy()
    starts = menus.left.to_numpy()
    bb = menus.backbone_id.to_numpy()
    proto = menus.protocol_id.to_numpy()
    if (test.shape!=(len(menus),) or test.dtype.kind!="b" or not test.any()
            or pool.ndim!=1 or pool.dtype.kind not in "iu" or len(np.unique(pool))!=len(pool)
            or np.any(pool<0) or np.any(pool>=len(menus)) or test[pool].any()
            or not np.all(sizes[pool]==2) or np.any(sizes[test]<2)
            or len(set(bb[pool]))<NBUY or set(bb[test]) & set(bb[pool])
            or set(proto[test]) & set(proto[pool]) or base.RIDGE<=0.
            or not np.array_equal(starts,np.cumsum(sizes)-sizes)):
        raise ValueError("Expected B_28 test mask, ordered menus and isolated purchase pool")
    left = starts[pool]
    q = np.flatnonzero(np.repeat(test,sizes))
    lengths = sizes[test]
    offsets = np.cumsum(lengths)-lengths
    groups = [(int(n),offsets[lengths==n,None]+np.arange(n)) for n in np.unique(lengths)]

    # Each observation is the first minus the second option in stored order,
    # exactly the sqrt(2)*Helmert(2) contrast from measure_reuse.reuse.
    prior = np.asarray(prior,dtype=float)
    m0 = prior[q]
    d0 = prior[left]-prior[left+1]
    c0 = gram[np.ix_(q,left)]-gram[np.ix_(q,left+1)]
    k0 = query.contrast_kernel(gram,left,left+1,left,left+1)
    if (not all(np.isfinite(x).all() for x in (m0,d0,c0,k0))
            or not np.allclose(k0,k0.T,atol=1e-10,rtol=0.)):
        raise ValueError("Invalid kernel or prior")
    mean,pair = m0.copy(),d0.copy()
    cross,cov = c0.copy(),k0.copy()
    available = np.ones(len(pool),dtype=bool)
    selected,answers = [],[]
    for step in range(1,NBUY+1):
        candidates = np.flatnonzero(available)
        var = np.diag(cov)[candidates]
        if not len(var) or var.min() < -1e-9 or not np.isfinite(var).all():
            raise ValueError("Invalid conditional contrast variance")
        noise = np.maximum(var,0.)+base.RIDGE
        # A candidate contrast has distribution N(pair[k],noise[k]). Its
        # effect on every query mean is cross[:,k]/sqrt(noise[k]) times Z.
        gain = _gain(groups,mean,cross[:,candidates]/np.sqrt(noise)[None,:])
        # Exact ties use pool order. If all gains vanish, maximize variance.
        i = int(np.argmax(gain if gain.max()>0. else noise))
        k = int(candidates[i])
        j = int(pool[k])
        selected.append(k)
        if trace is not None:
            trace.append(dict(step=step,menu_index=j,expected_gain=float(gain[i]),
                              conditional_variance=float(noise[i]),remaining=len(candidates)))
        available[bb[pool]==bb[j]] = False
        col = cov[:,k].copy()
        slope = cross[:,k].copy()/noise[i]
        if observe is not None:
            # Only the chosen menu is revealed, after its selection is fixed.
            observed = np.asarray(observe(j),dtype=float)
            if observed.shape!=(2,) or not np.isfinite(observed).all():
                raise ValueError("Expected one finite ordered pair for the purchased menu")
            answers.append(float(observed[0]-observed[1]))
            innovation = answers[-1]-pair[k]
            mean += slope*innovation
            pair += (col/noise[i])*innovation
        # Fixed mode uses a zero innovation (current predictive mean) here.
        # Both modes remove information already covered by earlier purchases.
        cross -= np.outer(slope,col)
        cov -= np.outer(col,col)/noise[i]

        # Verify the sequential recursion against a joint B_21 solve at
        # every prefix. Recheck the covariance on the next decision pool.
        take = np.asarray(selected,dtype=int)
        system = k0[np.ix_(take,take)]+base.RIDGE*np.eye(len(take))
        if observe is not None:
            beta = np.linalg.solve(system,np.asarray(answers)-d0[take])
            if (not np.allclose(mean,m0+c0[:,take]@beta,atol=1e-9,rtol=0.)
                    or not np.allclose(pair,d0+k0[:,take]@beta,atol=1e-9,rtol=0.)):
                raise ValueError("Adaptive posterior differs from the joint contrast update")
        weights = np.linalg.solve(system,k0[take,:])
        expected = np.diag(k0)-np.sum(k0[take,:]*weights,axis=0)
        if (not np.allclose(np.diag(cov),expected,atol=1e-9,rtol=0.)
                or not np.allclose(cross,c0-c0[:,take]@weights,atol=1e-9,rtol=0.)):
            raise ValueError("Knowledge-gradient covariance drift")
    return pool[np.asarray(selected,dtype=int)].astype(int,copy=True)


def order_fixed(menus,test,pool,gram,prior,trace=None):
    """Select eight menus before purchase using zero-innovation lookahead."""
    return _order(menus,test,pool,gram,prior,None,trace)


def order_adaptive(menus,test,pool,gram,prior,observe,trace=None):
    """Choose each next menu after the real contrasts of earlier purchases."""
    if not callable(observe):
        raise TypeError("Supply the B_28 purchase callback")
    return _order(menus,test,pool,gram,prior,observe,trace)
