"""Scale-free minimax binary decision with one randomized linear observation.

solve(G, h) takes a positive definite reference Gram and its inner products
with a UNIT target contrast. All calculations use structure only. Execution
as a script evaluates the original calendar pools in the study archive.
"""
from argparse import ArgumentParser
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, nnls

TOL = dict(dual_feasibility_tolerance=1e-10, primal_feasibility_tolerance=1e-10)


def _faces(g, h):
    """Enumerate the perpendicular projections for every active subset."""
    n = len(h)
    signs = np.empty((2**n, n), dtype=np.int8)
    radii = np.zeros(2**n)
    masks = np.arange(2**n)[:, None] & (1 << np.arange(n))
    active = masks != 0
    size = active.sum(1)
    for k in range(n + 1):
        cols = np.flatnonzero(size == k)
        coeff = np.zeros((len(cols), n))
        if k:
            idx = np.where(active[cols])[1].reshape(len(cols), k)
            block = g[idx[:, :, None], idx[:, None, :]]
            coeff[active[cols]] = np.linalg.solve(block, h[idx, None]).ravel()
        inner = h[None, :] - coeff @ g
        # Exact zero for active constraints. Treat numerical near-ties as
        # free for the upper bound. Correct any near-tie in the dual below.
        signs[cols] = np.where(active[cols] | (abs(inner) < 1e-11*np.sqrt(np.diag(g))[None,:]), 0, np.sign(inner))
        ss = 1.-coeff@h
        if np.any(ss < -1e-9):
            raise ValueError("Contrast Gram is not positive semidefinite")
        radii[cols] = np.sqrt(np.maximum(0., ss))
    return signs.astype(float), radii


def _dual(g, h, sign, d, mass):
    """Convert active LP multipliers into witnesses on strict orthant limits.

    For the proposed zeros Z project a onto ker(V_Z). The new residual
    attains the stated d_Z. Outside Z use the signs of the NEW residual,
    freeing additional exact ties. At near-ties the returned bound is for
    this alternative adversary and need not equal the LP objective.
    """
    weight = np.maximum(mass, 0.)
    if weight.sum() == 0.:
        return 0., []
    weight /= weight.sum()
    hsum = 0.
    center = np.zeros_like(h)
    width = np.zeros_like(h)
    records = []
    for s, delta, w in zip(sign, d, weight):
        if not w:
            continue
        zero = s == 0
        beta = np.linalg.solve(g[np.ix_(zero, zero)], h[zero])
        dist = np.sqrt(max(0., 1. - beta @ h[zero]))
        sign_actual = np.sign(h - g[:, zero] @ beta)
        sign_actual[zero] = 0.
        hsum += w*dist
        center += w*dist*sign_actual
        width += w*dist*(sign_actual == 0.)
        records.append(dict(zero_mask=int(np.sum((1 << np.arange(len(h)))[zero])),
                            mass=float(w), residual=float(dist)))
    penalty = np.max(np.maximum(0., np.abs(center)-width))
    return float((hsum-penalty)/2), records


def solve(gram, cross):
    """Return minimax risk bounds, signed selection weights, and dual witnesses.

    Choose reference j with probability abs(b_j). Follow sign(b_j*y_j) with
    uniform ties. Any unused probability chooses a measurement then ignores it
    and guesses uniformly. Costs exactly one reference in all cases.
    """
    g, h = np.asarray(gram, float), np.asarray(cross, float)
    n = len(h)
    if h.shape != (n,) or g.shape != (n,n) or not 1 <= n <= 16:
        raise ValueError("One to sixteen observations required")
    if not (np.isfinite(h).all() and np.isfinite(g).all() and np.allclose(g, g.T)):
        raise ValueError("Invalid geometry")
    g = (g+g.T)/2
    np.linalg.cholesky(g)
    s, d = _faces(g, h)
    t = d/2
    idx = np.unique(np.r_[0, 2**n-1, 1 << np.arange(n)])
    for steps in range(1, 257):
        # b = positive - negative, with total mass at most 1.
        # When a sign is free it can defeat either orientation.
        v = s[idx]
        x = np.where(v == 0., 1., -v)
        y = np.where(v == 0., 1., v)
        cons = np.column_stack((x*t[idx,None], y*t[idx,None], -np.ones(len(idx))))
        res = linprog(np.r_[np.zeros(2*n), 1.],
                      A_ub=np.vstack((cons, np.r_[np.ones(2*n), 0.])),
                      b_ub=np.r_[-t[idx], 1.], options=TOL, method='highs-ds')
        if not res.success:
            raise ArithmeticError(res.message)
        b = res.x[:n]-res.x[n:2*n]
        b /= max(1., np.abs(b).sum())
        risk = t*(1.-s@b+(s == 0.)@np.abs(b))
        upper = float(risk.max())
        if upper <= res.fun+1e-10:
            break
        ords = np.argsort(-risk, kind='stable')[:64]
        idx = np.union1d(idx, ords[risk[ords] > res.fun+1e-10])
    else:
        raise ArithmeticError("Constraint generation failed")
    lower, witnesses = _dual(g,h,s[idx],d[idx],-res.ineqlin.marginals[:-1])
    single = d[1 << np.arange(n)].min()
    full = d[-1]
    best = float(single/(1+single))
    floor = float(full/(1+full))
    if not (abs(upper-lower) < 2e-9 and floor <= lower+2e-9 and upper <= best+2e-9):
        raise ArithmeticError((lower, upper, floor, best))
    stats = dict(references=n, faces=len(t), iterations=steps, rows=len(idx),
                 full_bank=floor, deterministic=best, lower=lower, upper=upper,
                 gap=abs(upper-lower), guaranteed_reduction=best-upper,
                 uniform_mass=float(max(0., 1.-np.abs(b).sum())))
    return b, stats, witnesses


def explicit_orthant(v, a):
    """Independent small-case check by projection onto every sign cone's polar."""
    sign = np.array(list(product([-1., 1.], repeat=len(v))))
    d = np.array([nnls(-(s[:,None]*v).T, a)[1] for s in sign])
    n = len(v)
    cons = np.column_stack((-d[:,None]*sign/2, d[:,None]*sign/2, -np.ones(len(d))))
    lp = linprog(np.r_[np.zeros(2*n), 1.],
                 A_ub=np.vstack((cons,np.r_[np.ones(2*n),0.])),
                 b_ub=np.r_[-d/2,1.], options=TOL, method='highs-ds')
    if not lp.success:
        raise ArithmeticError(lp.message)
    return lp.fun


def check():
    rng = np.random.default_rng(20261214)
    records = []
    a = np.array([1., 0.])
    for d in [.1, .3, .5, .8, .99]:
        v = np.array([[np.sqrt(1.-d*d), d], [np.sqrt(1.-d*d), -d]])
        for n in (1, 2):
            w = v[:n]
            b, row, _ = solve(w@w.T, w@a)
            expected = d/(1+d) if n==1 else d/2
            np.testing.assert_allclose(row['upper'], expected, rtol=0, atol=1e-9)
            records.append(dict(kind='single' if n==1 else 'mirror', d=d,
                                expected=expected, measured=row['upper']))
    worst = 0.
    for n in range(1, 7):
        for _ in range(6):
            a = rng.normal(size=n+2)
            a /= np.linalg.norm(a)
            v = rng.normal(size=(n,n+2))
            b, diag, _ = solve(v@v.T, v@a)
            alt = explicit_orthant(v, a)
            worst = max(worst, abs(alt-diag['upper']))
            assert abs(alt-diag['upper']) < 2e-9
    for h, value in [(np.zeros(2), .5), (np.array([1.,0.]), 0.)]:
        np.testing.assert_allclose(solve(np.eye(2),h)[1]['upper'], value, atol=1e-9)
    for scale in (1e-12, 1., 1e12):
        np.testing.assert_allclose(solve([[scale**2]], [.6*scale])[1]['upper'],4/9,atol=1e-10,rtol=0)
    return dict(rescaling_checks=3, analytic=records, degenerate=2, random_orthant_checks=36, max_error=worst)


def calendar_data():
    """Use frozen eligibility and the authors' structures. No measured y values."""
    import csv
    import pandas as pd
    import external_menus as m
    import multicentre_score as S
    from recovered_query import AUTHOR, PIN, SRC
    x = S.check()
    x = x[x.source != '2018_Kaneda'].reset_index(drop=True)
    assert m.sha(AUTHOR) == PIN
    with AUTHOR.open() as f:
        g = {k.strip():m.canon(v) for k,v in list(csv.reader(f))[1:] if k.strip() in ('2a','2b')}
    ed = [m.edits_for(v)[0] for v in g.values()]
    p, = set(ed[0]) & set(ed[1])
    opts = []
    for name, v in g.items():
        opts.append(dict(source=SRC,cluster=SRC,group_id=m.identity(SRC+p,'m'),
                    pair_id=m.identity(SRC+p+v,'o'),parent_smiles=p,variant_smiles=v,
                    parent_n_idx=m.edits_for(v)[0][p][0]))
    return pd.concat([x,pd.DataFrame(opts).sort_values('pair_id')],ignore_index=True)


def run(out):
    import pandas as pd
    import multicentre_lock as L
    from rdkit import rdBase
    out.mkdir(exist_ok=True,parents=True)
    tests = check()
    data = calendar_data()
    k = L.base.design_matrix(data)
    assert L.base.RIDGE == .25
    years = data.source.str[:4].astype(int)
    starts = years.groupby(data.cluster).transform('min')
    details, designs, dual = [], [], []
    for end, count in [(2020,9),(2021,10),(2023,14)]:
        pool = data[years<=end]
        query = data[starts>end]
        assert not any(L.separation(pool,query).values())
        pairs = np.stack([ix for ix in L.menus(pool) if len(ix)==2])
        assert len(pairs)==count
        l, r = pairs.T
        c = k[:, l] - k[:, r]
        g = c[l] - c[r] + .25*np.eye(len(l))
        for i,j in L.menus(query):
            tau = np.sqrt(k[i,i]+k[j,j]-2*k[i,j])
            h = (c[i]-c[j])/tau
            b, row, witnesses = solve(g,h)
            key = dict(end=end, source=data.source[i], menu=data.group_id[i],
                       first=data.pair_id[i], second=data.pair_id[j])
            details.append(dict(**key, contrast_norm=tau, **row))
            for z, (a, d) in enumerate(pairs):
                designs.append(dict(**key, slot=z, left=data.pair_id[a],right=data.pair_id[d],
                                    signed_mass=b[z]))
            dual.extend(dict(**key,**p) for p in witnesses)
    for name,rows in [('risks',details),('design',designs),('witnesses',dual)]:
        pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False,float_format='%.17g',lineterminator='\n')
    tests.update(problems=len(details), total_faces=sum(r['faces'] for r in details),
                 max_gap=max(r['gap'] for r in details), ridge=.25, kernels='original',
                 rdkit=rdBase.rdkitVersion, query_labels_used=False)
    assert tests['problems']==10
    (out/'checks.json').write_text(json.dumps(tests,indent=2)+'\n')
    print(pd.DataFrame(details)[['end','source','references','deterministic','upper',
                                 'gap','guaranteed_reduction','full_bank']].to_string(index=False,float_format='%.12g'))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    from rdkit import rdBase
    ap = ArgumentParser()
    ap.add_argument('--out',type=Path,required=True)
    with threadpool_limits(limits=1),rdBase.BlockLogs():
        run(ap.parse_args().out)
