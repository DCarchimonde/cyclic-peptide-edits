"""Baseline-aware diagnostics for arbitrary finite linear decision problems.

Only NumPy and SciPy are required. Each feature or observation occupies one ROW.
All reference and query features must be in the same coordinates. For an error
budget, append sqrt(lambda)*I to references and zeros to the action vectors.
"""
import numpy as np
from scipy.optimize import linprog


def _space(m,tol=1e-11):
    """Orthonormal basis for the row span. Equilibrate nonzero rows first."""
    sizes=np.linalg.norm(m,axis=1)
    h=m[sizes>0]/sizes[sizes>0,None]
    _,s,q=np.linalg.svd(h,full_matrices=False)
    return q[s>tol*max(s,default=0.)].T


def _geometry(actions,observations,baseline):
    p=np.asarray(actions,dtype=float)
    if p.ndim!=2 or not p.size:raise ValueError('nonempty 2D action features required')
    n,k=p.shape
    v=np.asarray(observations,dtype=float)
    if not v.size:v=np.empty((0,k))
    if v.ndim!=2 or v.shape[1]!=k:raise ValueError('incompatible feature dimensions')
    if not (np.isfinite(p).all() and np.isfinite(v).all()):raise ValueError('nonfinite input')
    base=np.ones(n)/n if baseline is None else np.asarray(baseline,dtype=float)
    if base.shape!=(n,) or not (base>0).all() or abs(base.sum()-1)>1e-10:
        raise ValueError('baseline must be a probability vector with positive entries')
    base=base/base.sum()
    a=p-p[0]
    return a-base@a,v,_space(v),base


def diagnose(actions,observations,baseline=None):
    """Return the known-ball test, protected scale-free risk and binary bounds.

    strict_improvement is None numerically close to the tie-energy boundary.
    For near-dependent subspaces, inspect singular values at the working scale.
    The binary entries assume a uniform baseline and unit-length rescaling.
    """
    a,v,q,p0=_geometry(actions,observations,baseline)
    lengths=np.linalg.norm(a,axis=1)
    r=lengths.max()
    if not r:
        return dict(radius=0.,strict_improvement=False,protected_scale_risk=0.,
                    maximum_visible_fraction=0.,tie_energy={},farthest=[])
    u=_space(a)
    gamma=min(1.,float(np.linalg.norm(q.T@u,ord=2)**2)) if q.size else 0.
    far=np.flatnonzero(lengths>=r*(1-1e-10))
    E=np.vstack([q.T,u.T])
    rhs=np.vstack([q.T@(a[far].T/r),np.zeros((u.shape[1],len(far)))])
    z=np.linalg.lstsq(E,rhs,rcond=1e-11)[0]
    energies=np.sum(z**2,axis=0)
    energies[np.linalg.norm(E@z-rhs,axis=0)>1e-8]=np.inf
    low=energies.min()
    strict=None if abs(low-1.)<1e-8 else bool(low>1.)
    # Independent measure for unknown scale. The baseline has full support.
    # Project a_i onto conv(a) intersect V via a convex QP and certify the
    # projection variational inequality with a separate linear optimization.
    from scipy.optimize import minimize
    h=a/r
    residual=h-(h@q)@q.T
    vec,s,_=np.linalg.svd(residual,full_matrices=False)
    B=np.vstack([np.ones(len(h)),vec[:,s>1e-10].T])
    b=np.r_[1.,np.zeros(len(B)-1)]
    if len(B)==len(h):dist=1.
    elif len(B)==1:dist=0.
    else:
        dist=0.
        for x in h:
            def fun(p):
                e=p@h-x
                return .5*e@e,h@e
            opt=minimize(fun,p0,jac=True,bounds=[(0.,1.)]*len(h),method='SLSQP',
                constraints=dict(type='eq',fun=lambda p:B@p-b,jac=lambda p:B),
                options=dict(ftol=1.e-14,maxiter=500))
            y=opt.x@h
            check=linprog(-h@(x-y),A_eq=B,b_eq=b,method='highs')
            if (not opt.success or not check.success or
                    np.linalg.norm(B@opt.x-b)>1.e-8 or -check.fun-y@(x-y)>2.e-7):
                raise ArithmeticError('projection not certified')
            dist=max(dist,np.linalg.norm(x-y))
    result=dict(radius=float(r),strict_improvement=strict,protected_scale_risk=float(dist*r),
                maximum_visible_fraction=gamma,tie_energy=dict(zip(far.tolist(),energies.tolist())),
                farthest=far.tolist())
    if len(h)==2 and abs(p0[0]-.5)<1.e-12:
        d=np.sqrt(max(0.,1.-gamma))
        if np.linalg.norm(h-(h@q)@q.T)<1.e-10:d=0.
        result.update(maximum_conditional_bias=float((1.-d)/(1.+d)),
                      scale_risk_unrestricted=float(d/(1.+d)))
    return result


def protected_choice(actions,observations,values,baseline=None):
    """Best exactly protected expected score at any scale, for this transcript."""
    a,v,q,p0=_geometry(actions,observations,baseline)
    y=np.asarray(values,dtype=float)
    if y.shape!=(len(v),) or not np.isfinite(y).all():raise ValueError('invalid observations')
    if not q.size:
        if np.any(y!=0.):raise ValueError('impossible transcript')
        return p0
    u=q@np.linalg.lstsq(v@q,y,rcond=1e-11)[0]
    if np.linalg.norm(v@u-y)>1.e-9*max(1.,np.linalg.norm(y)):raise ValueError('inconsistent transcript')
    r=np.linalg.norm(a,axis=1).max()
    if not r or not np.linalg.norm(u):return p0
    h=a/r
    residual=h-(h@q)@q.T
    z,s,_=np.linalg.svd(residual,full_matrices=False)
    B=np.vstack([np.ones(len(h)),z[:,s>1e-10].T])
    obj=h@(u/np.linalg.norm(u))
    fit=linprog(-obj,A_eq=B,b_eq=np.r_[1.,np.zeros(len(B)-1)],method='highs')
    if not fit.success or np.linalg.norm(fit.x@residual)>1.e-8 or fit.fun>1.e-8:
        raise ArithmeticError('failed to recover protected recommendation')
    return fit.x if fit.fun < -1.e-12 else p0
