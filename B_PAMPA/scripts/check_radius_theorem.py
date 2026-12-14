"""Synthetic checks for the finite-menu noiseless decision radius.

The primal computation enumerates circumcenters in explicit coordinates.
A separate simplex QP checks the variance dual and the constructive rule.
No experimental data, kernel fitting or random search over adversaries is used.
"""
from pathlib import Path
import argparse
from hashlib import sha256
from itertools import combinations, product
import json

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
import reference_radius as rr

SEED = 20261214123
TOL = 2.e-9
PACKAGE_TOL = 1.1e-6
NORMS = (0., .2, .65, .98, 1.)
SCENARIOS = ('empty','partial','dependent','covered','shared_residual')


def digest(path):
    return sha256(Path(path).read_bytes().replace(b'\r\n',b'\n')).hexdigest()


def save(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def dimension(z):
    return int(np.linalg.matrix_rank(z-z[0],tol=1.e-11))


def faces(z):
    # For a fixed barycenter the linear term admits a basic feasible maximizer.
    for k in range(1,dimension(z)+2):
        for j in combinations(range(len(z)),k):
            yield np.array(j)


def smallest_ball(z):
    """Enumerate affinely independent faces. Minimize max distance over centers."""
    best=np.inf
    for j in faces(z):
        a=z[j[0]]
        diff=z[j[1:]]-a
        if len(diff):
            v,_,rank,_=np.linalg.lstsq(diff,(diff**2).sum(axis=1)*.5,rcond=1.e-11)
            if rank!=len(diff):
                continue
            p=a+v
        else:
            p=a
        candidate=np.linalg.norm(z-p,axis=1).max()
        if candidate<best:
            best,center=candidate,p.copy()
    return float(best),center


def simplex_qp(z,linear,strength):
    """Maximize p.linear - strength/2 ||p z||^2. Verify global KKT conditions."""
    h=strength*(z@z.T)
    for j in faces(z):
        q=np.ones((len(j)+1,len(j)+1))
        q[:-1,:-1]=h[np.ix_(j,j)]
        q[-1,-1]=0.
        try:
            sol=np.linalg.solve(q,np.r_[linear[j],1.])[:-1]
        except np.linalg.LinAlgError:
            continue
        if not np.isfinite(sol).all() or sol.min()<-1.e-11 or abs(sol.sum()-1)>1.e-11:
            continue
        p=np.zeros(len(z))
        p[j]=np.maximum(sol,0.)
        p/=p.sum()
        grad=linear-h@p
        gap=grad.max()-p@grad
        if gap<1.e-10:
            return p,float(max(0.,gap))
    raise ArithmeticError('No feasible KKT support found')


def synthetic():
    rng=np.random.default_rng(SEED)
    # Each of the nine pairs of menu sizes occurs once per scenario.
    sizes=[(k,) for k in (2,3,4)] + list(product((2,3,4),repeat=2))
    for scenario in SCENARIOS:
        for shape in sizes:
            basis=np.linalg.qr(rng.normal(size=(5,5)))[0]
            ref=basis[:2]
            x=rng.normal(size=(sum(shape),5))
            x/=np.linalg.norm(x,axis=1,keepdims=True)
            if scenario=='empty':
                ref=basis[:0]
            elif scenario=='dependent':
                ref=np.stack([*ref,ref[0],ref[0]+ref[1],2*ref[1],np.zeros(5)])
            elif scenario=='covered':
                ref=basis
            elif scenario=='shared_residual':
                x=(x@ref.T)@ref+.25*basis[2]
            weights=np.ones(1) if len(shape)==1 else np.array([.37,.63])
            yield scenario,shape,weights,x,ref,None
    # Dependence across menus changes the joint radius despite equal marginal radii.
    basis=np.eye(5)
    for name,direction,value in [('orthogonal',1,1/np.sqrt(2)),('parallel',0,1.)]:
        x=np.stack([basis[0],-basis[0],basis[direction],-basis[direction]])
        yield name,(2,2),np.array([.5,.5]),x,basis[2:3],value


def independent_choices(shape,weights):
    bounds=np.cumsum((0,*shape))
    rows=[]
    for indices in product(*(range(a,b) for a,b in zip(bounds[:-1],bounds[1:]))):
        p=np.zeros(bounds[-1])
        p[list(indices)]=weights
        rows.append(p)
    return np.stack(rows)


def validate_case(case,config,results,observations):
    scenario,shape,weights,x,ref,known=config
    # Construct two endpoint vectors for every observed difference.
    stacked=np.vstack([x,np.stack([ref/2,-ref/2],axis=1).reshape(-1,x.shape[1])])
    g=stacked@stacked.T
    left=np.arange(len(x),len(stacked),2)
    projected,rank=rr.residual(g,np.arange(len(x)),left)
    _,sigma,vh=np.linalg.svd(ref,full_matrices=False)
    basis=vh[sigma>1.e-11]
    if rank!=len(basis):
        raise ArithmeticError('Projection rank mismatch')
    z0=x-(x@basis.T)@basis
    choices=independent_choices(shape,weights)
    np.testing.assert_array_equal(choices,rr.choices(np.asarray(shape),weights))
    phi,z=choices@x,choices@z0
    gram=choices@projected@choices.T
    gram_error=float(np.max(np.abs(gram-z@z.T)))
    radius,center=smallest_ball(z)
    p,gap=simplex_qp(z,np.sum(z*z,axis=1),2.)
    dual_sq=p@np.sum(z*z,axis=1)-np.linalg.norm(p@z)**2
    dual=float(np.sqrt(max(0.,dual_sq)))
    dual_gap=float(abs(radius**2-dual_sq))
    center_error=float(np.linalg.norm(center-p@z))
    if max(gram_error,dual_gap,center_error,gap)>TOL:
        raise ArithmeticError('Primal, dual or coordinate certificate failed')
    if known is not None and abs(radius-known)>TOL:
        raise ArithmeticError('Analytic joint value changed')
    if scenario in ('covered','shared_residual') and radius>TOL:
        raise ArithmeticError('Fully identified contrasts retained positive regret')
    bounds=np.cumsum((0,*shape))
    radii=np.array([smallest_ball(z0[a:b])[0] for a,b in zip(bounds[:-1],bounds[1:])])
    weighted=float(weights@radii)
    if radius>weighted+TOL:
        raise ArithmeticError('Joint radius exceeds sum of marginal radii')
    lb,ub=rr.batch_radius(gram)
    marginal_error=float(np.max(np.abs(radii-rr.radii(projected,np.asarray(shape)))))
    package_error=max(abs(lb-radius),abs(ub-radius),marginal_error)
    if package_error>PACKAGE_TOL:
        raise ArithmeticError('Reference implementation outside tolerance')
    label=dict(case=case,scenario=scenario,sizes='x'.join(map(str,shape)),rank=rank)
    results.append(dict(**label,measurements=len(ref),actions=len(phi),residual_dim=dimension(z),
        primal_radius=radius,dual_radius=dual,dual_gap_squared=dual_gap,center_error=center_error,
        gram_error=gram_error,dual_kkt=gap,batch_lower=lb,batch_upper=ub,
        marginal_error=marginal_error,weighted_sum=weighted,package_error=package_error))
    if rank:
        direction=np.arange(1,rank+1)@basis
        direction/=np.linalg.norm(direction)
    else:
        direction=np.zeros(x.shape[1])
    for observed_norm in (NORMS if rank else (0.,)):
        obs=ref@(observed_norm*direction)
        fixed=np.linalg.lstsq(ref,obs,rcond=1.e-11)[0]
        np.testing.assert_allclose(fixed,observed_norm*direction,atol=TOL,rtol=0)
        rho=float(np.sqrt(max(0.,1-observed_norm**2)))
        m=phi@fixed
        # Explicit constructive policy for nonzero, zero and saturated observations.
        if radius<1.e-11 or rho==0:
            pi=np.eye(len(phi))[m.argmax()]
            kkt=0.
        else:
            pi,kkt=simplex_qp(z-center,m,rho/radius)
        deviations=z-pi@z
        d=np.linalg.norm(deviations,axis=1)
        per_option=m-pi@m+rho*d
        worst=float(per_option.max())
        upper=float(rho*radius)
        if worst>upper+TOL or (observed_norm==0 and abs(worst-radius)>TOL):
            raise ArithmeticError('Decision bound failed')
        if radius>1.e-11 and rho:
            tight=upper-rho/(2*radius)*(np.sum((pi@z-center)**2)+(d-radius)**2)
            if (per_option>tight+TOL).any():
                raise ArithmeticError('Strengthened inequality failed')
        # Evaluate explicit adversaries in the original feature coordinates.
        directions=np.divide(deviations,d[:,None],out=np.zeros_like(deviations),where=d[:,None]>1.e-11)
        theta=fixed+rho*directions
        if np.max(np.linalg.norm(theta,axis=1))>1+TOL or not np.allclose(theta@ref.T,obs,atol=TOL,rtol=0):
            raise ArithmeticError('Adversarial parameter infeasible')
        values=theta@phi.T
        direct=float(np.max(values.max(axis=1)-values@pi))
        if abs(direct-worst)>TOL:
            raise ArithmeticError('Explicit adversary failed to recover worst loss')
        # Independent marginal draws must reproduce the joint recommendation's mean.
        marginal=pi@choices
        mean=(marginal@x)
        np.testing.assert_allclose(mean,pi@phi,rtol=0,atol=TOL)
        decomposed=sum(w*(theta@x[a:b].T).max(axis=1) for a,b,w in
                       zip(bounds[:-1],bounds[1:],weights,strict=True))-theta@mean
        np.testing.assert_allclose(decomposed,values.max(axis=1)-values@pi,rtol=0,atol=TOL)
        observations.append(dict(**label,observed_norm=observed_norm,rho=rho,kkt=kkt,
            support=int((pi>1.e-10).sum()),worst_loss=worst,direct_loss=direct,
            upper=upper,slack=upper-worst,direct_error=abs(worst-direct),
            probabilities=' '.join(format(v,'.16g') for v in pi)))


def run(out):
    out.mkdir(exist_ok=True,parents=True)
    if any(out.iterdir()):
        raise ValueError('Choose a fresh output directory')
    save(out/'plan.json',dict(seed=SEED,norms=NORMS,scenarios=SCENARIOS,dimensions=5,
        deterministic_examples=['orthogonal','parallel'],sizes=[2,3,4],pair_weights=[.37,.63],
        tolerance=TOL,package_tolerance=PACKAGE_TOL,code_lf={Path(f).name:digest(f) for f in (__file__,rr.__file__)},
        scope='Synthetic unit-ball verification only. Circumcenter primal, variance dual, certificate for the quadratic rule and explicit feasible worst-case perturbations.'))
    rows,obs=[],[]
    for i,config in enumerate(synthetic()):
        validate_case(i,config,rows,obs)
    table,checks=pd.DataFrame(rows),pd.DataFrame(obs)
    table.to_csv(out/'cases.csv',index=False,lineterminator='\n')
    checks.to_csv(out/'observations.csv',index=False,lineterminator='\n')
    status=dict(status='OK',cases=len(rows),single=int((~table.sizes.str.contains('x')).sum()),
        joint=int(table.sizes.str.contains('x').sum()),observations=len(obs),nonzero=int((checks.observed_norm>0).sum()),
        maximum_squared_duality_gap=float(table.dual_gap_squared.max()),
        maximum_center_discrepancy=float(table.center_error.max()),maximum_gram_discrepancy=float(table.gram_error.max()),
        maximum_package_discrepancy=float(table.package_error.max()),maximum_adversary_discrepancy=float(checks.direct_error.max()),
        maximum_bound_excess=float(max(0.,-checks.slack.min())),maximum_rule_kkt_gap=float(checks.kkt.max()),
        hashes={p.name:digest(p) for p in sorted(out.iterdir())})
    save(out/'status.json',status)
    print(json.dumps(status,indent=2))


if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('--out',type=Path,required=True)
    with threadpool_limits(limits=1):
        run(args.parse_args().out)
