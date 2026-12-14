"""Numerical checks for RELATIVE.md using only finite-dimensional synthetic examples.

Run with Python, NumPy and SciPy. Signed rules are solved on all strict and tied
sign cells by NNLS and linear programming. The finite-menu test uses two different
geometric calculations and an unrestricted linear program over completions.
Run python scripts/relative_checks.py --out results/frontier/relative_checks.json
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import json
import numpy as np
from numpy.linalg import norm
from scipy.linalg import null_space
from scipy.optimize import linprog, nnls

SEED = 20261214133
TOL = 2e-8
SLACK = (0., .025, .25, .5, .9, 1.)


def lp(c, **kwargs):
    return linprog(c, method='highs-ds', options={'primal_feasibility_tolerance':1e-9,
                   'dual_feasibility_tolerance':1e-9}, **kwargs)


def cone_width(a, normals):
    """Support on norm<=1 and normals @ x >=0, via projection on the polar."""
    normals = normals[norm(normals,axis=1)>1e-12]
    if not len(normals):
        return norm(a)
    return nnls(-normals.T,a,maxiter=2000)[1]


def cells(V,a):
    """Each zero coordinate is an equality. Nonzero signs have arbitrary magnitudes."""
    signs = np.asarray(list(product((-1,0,1), repeat=len(V))),float)
    widths = []
    for s in signs:
        Q = null_space(V[s==0])
        N = s[s!=0,None]*V[s!=0]
        widths.append(cone_width(a@Q,N@Q) if Q.shape[1] else 0.)
    widths = np.asarray(widths)
    return signs,widths


def solve(S,r,eta,compact=None,objective=None):
    """Variables are positive/negative branch masses plus a worst-case loss."""
    n = S.shape[1]
    B = np.c_[np.eye(n),-np.eye(n)]
    cap = -S@B if compact is None else compact
    risk = -.5*r[:,None]*(S@B)
    constraints = np.vstack([np.c_[risk,-np.ones(len(S))],np.c_[cap,np.zeros(len(cap))],
                             np.r_[np.ones(2*n),0.]])
    rhs = np.r_[-.5*r,np.full(len(cap),eta),1.]
    cost = np.r_[np.zeros(2*n),1.] if objective is None else np.r_[objective@B,0.]
    res = lp(cost,A_ub=constraints,b_ub=rhs)
    assert res.success, res.message
    return res.fun,B@res.x[:-1]


def examples(rng):
    yield 'obtuse',np.array([[-1.,1.],[2.,-1.]]),np.array([1.,1.]),0.
    yield 'right',np.array([[0.,1.],[1.,-1.]]),np.array([1.,1.]),0.
    yield 'acute_reversed',np.array([[1.,.75],[-1.,.75]]),np.array([1.,-1.]),0.
    for m in range(1,6):
        for k in range(1,m+1):
            for j in range(3):
                # Bounded conditioning and nontrivial inactive coordinates.
                Q = np.linalg.qr(rng.normal(size=(m+2,m)))[0]
                V = (np.eye(m)+.30*rng.normal(size=(m,m)))@Q.T
                assert np.linalg.cond(V)<200
                c = np.zeros(m)
                c[rng.choice(m,k,replace=False)] = rng.choice([-1.,1.],k)*rng.uniform(.35,2.,k)
                yield 'span',V,c,0.
                if j==0:
                    yield 'residual',V,c,float(rng.uniform(.15,1.))


def signed_checks(rng):
    cases, examples_out, errors = Counter(),{},Counter()
    cells_total = tied = lp_pairs = probes = 0
    for name,V,c,residual in examples(rng):
        a = c@V
        if residual:
            a += residual*null_space(V)[:,0]
        a /= norm(a)
        assert np.linalg.matrix_rank(V)==len(V)
        S,r = cells(V,a)
        cells_total += len(S)
        tied += int(np.any(S==0,axis=1).sum())
        allowed = r>1e-10
        active = np.flatnonzero(c)
        k = len(active)
        realizable = np.any(S*c>0,axis=1) if not residual else np.ones(len(S),bool)
        assert np.array_equal(allowed,realizable)
        S,r = S[allowed],r[allowed]
        m = len(V)
        if residual:
            cases['positive_full_residual'] += 1
            compact = np.ones((1,2*m))
        else:
            cases['one' if k==1 else 'two' if k==2 else 'three_or_more'] += 1
            compact = np.ones((k,2*m))
            for row,j in enumerate(active):
                compact[row,j],compact[row,j+m] = -np.sign(c[j]),np.sign(c[j])
        # Compare the exact pointwise slack needed by arbitrary signed rules.
        for b in rng.normal(size=(20,m)):
            b *= rng.uniform()/norm(b,1)
            exhaustive = max(0.,-min(S@b))
            formula = max(0.,max(compact@np.r_[np.maximum(b,0),np.maximum(-b,0)]))
            errors['cap'] = max(errors['cap'], abs(exhaustive-formula))
            probes += 1
        curve = []
        for eta in SLACK:
            t,b = solve(S,r,eta)
            u,_ = solve(S,r,eta,compact)
            errors['LP'] = max(errors['LP'],abs(t-u),abs(t-max(.5*r*(1-S@b))))
            assert min(S@b)>=-eta-TOL and norm(b,1)<=1+TOL
            curve.append((t,b))
            lp_pairs += 1
        if residual:
            upper,b = curve[-1]
            mass = norm(b,1)
            for eta,(value,_) in zip(SLACK,curve):
                limit = .5-min(eta/mass,1.)*(.5-upper) if mass>TOL else .5
                assert max(upper,(1-eta)/2)-TOL<=value<=limit+TOL
            continue
        t,_ = curve[0]
        # Certify forced equalities on the entire zero-slack feasible polytope.
        equalities = [np.eye(m)[j] for j in range(m) if j not in active] if k==2 else []
        predicted = 0.
        if k==2:
            direction = np.sign(c)
            min_alignment,_ = solve(S,r,0.,objective=direction)
            assert min_alignment>=-TOL
            rho = direction[active]*(V[active]@a)/norm(V[active],axis=1)
            D = np.sqrt(np.maximum(0.,1-np.maximum(0.,rho)**2))
            measured = [max(r[S[:,j]*direction[j]<0]) for j in active]
            errors['halfspace'] = max(errors['halfspace'],max(abs(D-measured)))
            predicted = max(D)/2
            errors['equal_mixture'] = max(errors['equal_mixture'],
                abs(predicted-max(.5*r*(1-.5*(S@direction)))))
            difference = np.eye(m)[active[0]]*direction[active[0]]-np.eye(m)[active[1]]*direction[active[1]]
            equalities.append(difference)
            if name!='span':
                examples_out[name] = dict(rho=rho.tolist(),D=D.tolist(),risk=t,
                    unsigned_projection_formula=float(np.sqrt(1-rho**2).max()/2))
        if k>=3:
            equalities = list(np.eye(m))
            predicted = .5
        for axis in equalities:
            for sign in (-1,1):
                opt,_ = solve(S,r,0.,objective=sign*axis)
                errors['forced_equalities'] = max(errors['forced_equalities'],abs(opt))
        errors['classification'] = max(errors['classification'],abs(predicted-t))
    assert max(errors.values())<TOL,errors
    return dict(banks=sum(cases.values()),cases=dict(cases),cells=cells_total,with_zero_sign=tied,cap_probes=probes,
                paired_LP_solves=lp_pairs,max_abs_errors=dict(errors),examples=examples_out)


def section(A,N):
    """Enumerate basic feasible weights for D = conv(rows of A) intersect ker(N)."""
    E = np.vstack((np.ones(len(A)),N@A.T))
    rhs = np.r_[1.,np.zeros(len(N))]
    rank = np.linalg.matrix_rank(E)
    vertices = []
    for ids in combinations(range(len(A)),rank):
        B = E[:,ids]
        p,_,d,_ = np.linalg.lstsq(B,rhs,rcond=None)
        if d<rank or min(p)<-1e-10 or norm(B@p-rhs)>1e-9:
            continue
        z = p@A[list(ids)]
        if not any(norm(z-v)<1e-9 for v in vertices):
            vertices.append(z)
    assert vertices
    return np.array(vertices),E,rhs


def nearest(a,Z):
    """Project onto each candidate simplex in the section, including its faces."""
    best = np.inf
    k = np.linalg.matrix_rank(Z-Z[0],tol=1e-10)
    for size in range(1,k+2):
        for ids in combinations(range(len(Z)),size):
            points = Z[list(ids)]
            w = points[0]
            if size>1:
                B = points[1:]-w
                u,_,rank,_ = np.linalg.lstsq(B.T,a-w,rcond=None)
                if rank<size-1 or min(u)<-1e-10 or sum(u)>1+1e-10:
                    continue
                w = w+u@B
            if norm(a-w)<best:
                best,z = norm(a-w),w
    assert max((Z-z)@(a-z))<TOL
    return best,z


def menus(rng):
    for h in (.5,1.):
        yield np.array([[1.,0.],[-1.,0.],[0.,h],[0.,-h]]),np.ones(4)/4,np.array([[0.,1.]])
    for n in ([0.,1.],[1.,1.]):
        yield np.array([[0.,0.],[2.,0.],[0.,1.]]),np.array([1.,0.,0.]),np.array([n])
    yield np.zeros((3,2)),np.ones(3)/3,np.eye(2)
    yield np.array([[1.,0.,0.],[0.,1.,0.],[0.,0.,0.]]),np.ones(3)/3,np.array([[1.,0.,0.],[0.,1.,0.]])
    for d in range(2,5):
        for r in range(d+1):
            for _ in range(2):
                actions = rng.normal(size=(d+2,d))
                p = rng.dirichlet(np.ones(len(actions)))
                N = np.linalg.qr(rng.normal(size=(d,d)))[0][:d-r]
                yield actions,p,N


def finite_checks(rng):
    cases = Counter()
    errors = Counter()
    for actions,p,N in menus(rng):
        A = actions-p@actions
        Z,E,rhs = section(A,N)
        # Independently maximize the support difference over normal cones of D.
        risk = max(cone_width(a-z,z-Z) for a in A for z in Z)
        dist,z = zip(*(nearest(a,Z) for a in A))
        errors['Hausdorff'] = max(errors['Hausdorff'],abs(max(dist)-risk))
        def support(x):
            result = lp(-A@x,A_eq=E,b_eq=rhs)
            assert result.success
            return -result.fun
        if max(dist)>1e-9:
            j = int(np.argmax(dist))
            direction = (A[j]-z[j])/dist[j]
            attained = max(A@direction)-support(direction)
            errors['attainment'] = max(errors['attainment'],abs(attained-risk))
        R = norm(A,axis=1)
        far = A[R>=R.max()-1e-9]
        improves = bool(risk<R.max()-1e-9)
        assert improves==all(support(a)>1e-9 for a in far)
        cases['strict' if improves else 'no_improvement'] += 1
        if min(p)>0:
            common = null_space(np.vstack((N,null_space(A).T)))
            assert improves==all(norm(a@common)>1e-9 for a in far)
            cases['positive_baseline'] += 1
        # Direct counterexample search over completions. The LP is allowed to be unbounded.
        Q = null_space(N)
        for eta in (0.,.3,1.):
            u = Q@rng.normal(size=Q.shape[1])
            for w in (np.zeros(A.shape[1]),rng.dirichlet(np.ones(len(A)))@A,Z[0]):
                D = w+eta*A
                test = lp(np.zeros(len(A)),A_eq=np.vstack((np.ones(len(A)),N@D.T)),
                          b_eq=rhs,A_ub=(-D@u)[None,:],b_ub=[0.])
                assert test.status in (0,2)
                direct = lp(np.r_[np.zeros(len(N)),1.],A_ub=np.c_[D@N.T,-np.ones(len(A))],
                            b_ub=-D@u,bounds=(None,None))
                assert direct.status in (0,3)
                assert test.success==(direct.success and direct.fun>=-TOL)
                cases['safe' if test.success else 'violation'] += 1
    assert max(errors.values())<TOL,errors
    return dict(menus=cases['strict']+cases['no_improvement'],
                transcript_tests=cases['safe']+cases['violation'],
                cases=dict(cases),max_abs_errors=dict(errors))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    out = parser.parse_args().out
    rng = np.random.default_rng(SEED)
    report = dict(seed=SEED,slack=SLACK,tolerance=TOL,signed=signed_checks(rng),finite=finite_checks(rng))
    out.parent.mkdir(exist_ok=True,parents=True)
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(out.read_text())
