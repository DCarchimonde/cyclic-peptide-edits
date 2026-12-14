"""Worst-case expected simple regret with a KNOWN norm bound.

The geometry routines through synthetic() require only numpy and scipy.
The archive runner additionally needs the B_PAMPA scripts and source caches.
It never uses quantitative outcomes to fit or check the structural rule.
"""
from pathlib import Path
from argparse import ArgumentParser
from itertools import product
import json
import numpy as np
from scipy.optimize import minimize


def sq(x, z):
    return np.sum((x@z)*x, axis=-1)


def ball(vertices, z, tol=2e-10):
    """Variance lower witness and farthest-vertex upper witness."""
    x = vertices - vertices.mean(axis=0)
    diag = sq(x, z)
    active = [int(diag.argmax())]
    w = np.ones(1)
    for _ in range(min(200, len(x))):
        a = x[active]
        k = a@z@a.T
        if len(a) > 1:
            s = max(1e-16, abs(k).max())
            def obj(v):
                return (v@k@v - v@np.diag(k))/s, (2*k@v - np.diag(k))/s
            opt = minimize(obj, w, jac=True, method='SLSQP', bounds=[(0., 1.)]*len(a),
                           constraints=[dict(type='eq', fun=lambda v: v.sum()-1.,
                                             jac=lambda v: np.ones_like(v))],
                           options=dict(ftol=1.e-14, maxiter=400))
            w = np.maximum(opt.x, 0.)
            w /= w.sum()
        # Equal-distance equations polish the active face. Every proposed
        # witness is checked directly, irrespective of the solver status.
        keep = w > 1.e-10
        h = k[np.ix_(keep, keep)]
        sys = np.ones((len(h)+1,)*2)
        sys[:-1, :-1] = 2*h
        sys[-1, -1] = 0.
        v = np.maximum(np.linalg.lstsq(sys, np.r_[np.diag(h), 1.], rcond=None)[0][:-1], 0.)
        v /= v.sum()
        for idx, lam in [(np.array(active)[keep], v), (np.array(active), w)]:
            p = lam@vertices[idx]
            distances = sq(vertices-p, z)
            j = int(distances.argmax())
            lower = np.sqrt(max(0., lam@distances[idx]))
            upper = np.sqrt(max(0., distances[j]))
            if upper-lower < tol:
                return p, upper, lower, idx, lam
        if j in active:
            raise ArithmeticError(('incomplete radius certificate', lower, upper))
        active.append(j)
        w = np.r_[w, 0.]
    raise ArithmeticError('radius iteration cap')


def menu_geometry(sizes, weights):
    if any(m < 2 for m in sizes) or min(weights) <= 0. or abs(sum(weights)-1.) > 1e-12:
        raise ValueError('positive weighted nontrivial menus required')
    eye = np.eye(sum(sizes))
    blocks, contrasts, uniform, groups = [], [], [], []
    ptr = 0
    for m, w in zip(sizes, weights, strict=True):
        idx = np.arange(ptr, ptr+m)
        rows = eye[idx]
        blocks.append(w*rows)
        contrasts.extend(rows[:-1]-rows[-1])
        groups.append(idx)
        uniform.extend([w/m]*m)
        ptr += m
    vertices = np.array([np.sum(a, axis=0) for a in product(*blocks)])
    return vertices, np.array(contrasts), np.array(uniform), groups


def certify(h, cross, raw, sizes, weights):
    """Return an implementable randomized one-reference rule and bounds.

    h = target Gram, raw = full reference Gram including error coordinates,
    cross = target by reference cross Gram. A high gap or a failed sufficient
    condition provides no evidence against the existence of a better rule.
    """
    a, f, uniform, groups = menu_geometry(sizes, weights)
    scale = np.sqrt(np.diag(raw))
    g = raw/np.outer(scale, scale)
    np.linalg.cholesky(g)
    c = cross/scale
    w = np.linalg.solve(g, c.T).T
    z = h - w@c.T
    z = (z + z.T)/2.
    if np.linalg.eigvalsh(z).min() < -1e-10:
        raise ValueError('non-PSD joint Gram')
    p, r, lower, idx, lam = ball(a, z)
    if r < 1.e-12:
        raise ValueError('degenerate radius requires separate analysis')
    u = a-p
    interior = bool(p.min() > 1e-9)
    b = f if interior else u[idx[lam > 1e-10]]
    lift = r*b.T@np.linalg.pinv(b@z@b.T, rcond=1e-11)@b@w
    # Reimpose zero row sums in every block, excluding zero-mass options.
    lift[p == 0.] = 0.
    for ix in groups:
        j = ix[p[ix].argmax()]
        lift[j] = -lift[ix[ix != j]].sum(axis=0)
    s = (abs(lift[p > 0.])/p[p > 0., None]).max(axis=0)
    d = s.sum()
    prob = s/d if d else np.full(len(s), 1./len(s))
    cap = min(1., 1./d) if d else 1.
    slopes = np.divide(lift, prob, out=np.zeros_like(lift), where=(prob > 0.))
    slack = (p[:, None] - cap*abs(slopes)).min()
    assert slack >= -2e-12 and p.min() >= 0.
    for i, ix in enumerate(groups):
        np.testing.assert_allclose(p[ix].sum(), weights[i], atol=1e-12, rtol=0.)
        np.testing.assert_allclose(slopes[ix].sum(axis=0), 0., atol=1e-12, rtol=0.)
    err = r*w - z@lift
    k = np.sqrt(max(0., np.linalg.eigvalsh(g).max()*np.linalg.eigvalsh(lift.T@z@lift).max()))/r
    if d <= 1.:
        kind = 'quadratic'
        j = r*r*np.linalg.inv(g) + r*(lift.T@w + w.T@lift) - lift.T@z@lift
        j = (j+j.T)/2.
        np.linalg.cholesky(j)
        correction = sq(u@err, np.linalg.inv(j))
        upper = (r*r + (sq(u, z)+correction).max())/(2*r)
        margin = float(np.linalg.eigvalsh(j).min())
    else:
        kind = 'clipped'
        margin = 4.*(np.sqrt(2.)-1.) - k*d
        if margin < 0.:
            raise ArithmeticError('clipping sufficient condition failed')
        upper = r + 2.*np.sqrt(max(0., sq(u@err, g).max()))/r
    p0, r0, lo0, _, _ = ball(a, h)
    stats = dict(menus=len(groups), actions=len(a), references=len(g), active=len(idx),
                 interior=interior, test=kind, D=d, K=k, KD=k*d, margin=margin,
                 cap=cap, initial=r0, initial_lower=lo0, lower=lower, radius=r, upper=upper,
                 gap=upper-lower, guaranteed_relative_gain=1.-upper/lo0, min_branch_mass=slack)
    return dict(stats=stats, center=p, no_data=p0, uniform=uniform, prob=prob, slopes=slopes,
                scale=scale, idx=idx, lam=lam, f=f, a=a, groups=groups)


def check_explicit(rule, phi, refs, seed):
    """Explicit-coordinate QR, null witness and randomized branch checks."""
    rng = np.random.default_rng(seed)
    v = refs/np.linalg.norm(refs, axis=1)[:, None]
    np.testing.assert_allclose(np.linalg.norm(refs, axis=1), rule['scale'], atol=2.e-12, rtol=0.)
    q, _ = np.linalg.qr(v.T, mode='reduced')
    residual = phi - (phi@q)@q.T
    a, p, s = rule['a'], rule['center'], rule['stats']
    lengths = np.linalg.norm((a-p)@residual, axis=1)
    low = np.sqrt(rule['lam']@(lengths[rule['idx']]**2))
    np.testing.assert_allclose([low, lengths.max()], [s['lower'], s['radius']], atol=2e-11, rtol=0.)
    null = (a[lengths.argmax()]-p)@residual/lengths.max()
    np.testing.assert_allclose(v@null, 0., atol=1.e-11, rtol=0.)
    x = rng.normal(size=(1024, phi.shape[1]))
    x /= np.linalg.norm(x, axis=1)[:, None]
    x = np.r_[null[None, :], v, -v, x, .5*x[:256]]
    y = np.clip(x@v.T, -s['cap'], s['cap'])
    branches = p[:, None] + rule['slopes'][None, :, :]*y[:, None, :]
    assert branches.min() >= -1e-12
    weighted = branches@rule['prob']
    value = x@phi.T
    regret = sum(weighted[:, ix].sum(axis=1)*value[:, ix].max(axis=1) for ix in rule['groups'])
    regret -= (weighted*value).sum(axis=1)
    assert abs(regret[0]-s['radius']) < 1e-11
    assert regret.max() <= s['upper']+1e-11
    return dict(states=len(x), qr_lower=low, null_loss=regret[0], max_loss=regret.max())


def synthetic():
    rows = []
    for i, b in enumerate([.05, .2, .35]):
        refs = np.eye(4)[:3]
        contrast = np.r_[b, b, b, np.sqrt(1.-3.*b*b)]
        phi = np.outer([.5, -.5], contrast)
        rule = certify(phi@phi.T, phi@refs.T, refs@refs.T, [2], [1.])
        expected = .5*np.sqrt(1.-3.*b*b)
        np.testing.assert_allclose([rule['stats'][k] for k in ('upper', 'lower')],
                                   expected, atol=1.e-11, rtol=0.)
        diagnostic = check_explicit(rule, phi, refs, 483+i)
        rows.append(dict(b=b, expected=expected, best_fixed=.5*np.sqrt(1.-b*b),
                         **rule['stats'], **diagnostic))
    assert rows[-1]['test'] == 'clipped'
    return rows


def orthogonal(weights, panels):
    """Projection primal and random-sign dual for independent binary tasks."""
    w = np.asarray(weights, float)
    z = np.asarray(panels, float)
    if z.ndim != 2 or z.shape[1] != len(w) or np.any(w <= 0.) or not np.isin(z, [0., 1.]).all():
        raise ValueError('positive weights and binary rows required')
    misses = (1.-z)*w
    def cost(pi):
        t = pi@misses
        return t@t, 2.*misses@t
    opt = minimize(cost, np.full(len(z), 1./len(z)), jac=True, method='SLSQP',
                   bounds=[(0., 1.)]*len(z),
                   constraints=[dict(type='eq', fun=lambda v:v.sum()-1., jac=lambda v:np.ones_like(v))],
                   options=dict(ftol=1e-14, maxiter=500))
    pi = np.maximum(0., opt.x)
    pi /= pi.sum()
    b = pi@misses
    length = np.linalg.norm(b)
    t = b/length if length else b
    return pi, t, (misses@t).min()/2., length/2.


def orthogonal_tests():
    w = np.array([.30, .25, .20, .15, .10])
    costs = np.array([1, 2, 2, 3, 1])
    z = np.array(list(product([0, 1], repeat=len(w))))
    rows = []
    for k in range(1, len(w)+1):
        feasible = z[z.sum(axis=1) == k]
        _, _, lo, hi = orthogonal(np.full(len(w), 1./len(w)), feasible)
        exact = (len(w)-k)/(2.*len(w)*np.sqrt(len(w)))
        np.testing.assert_allclose([lo, hi], exact, atol=1.e-10, rtol=0.)
        rows.append(dict(case='equal', budget=k, lower=lo, upper=hi, exact=exact))
        feasible = z[(z@costs <= k) & (z[:, 1]+z[:, 2] <= 1)]
        pi, t, lo, hi = orthogonal(w, feasible)
        if not -1.e-12 <= hi-lo < 1.e-7:
            raise ArithmeticError(('projection gap', lo, hi))
        rows.append(dict(case='unequal', budget=k, lower=lo, upper=hi,
                         inclusion=' '.join(map(str, pi@feasible)), magnitudes=' '.join(map(str, t))))
    return rows


def cases(data):
    data = data.copy()
    data.loc[data.source == '2021_Golosov', 'backbone'] = 'recovered'
    x = data[data.source != '2021_Golosov']
    for cl, q in x.groupby('cluster'):
        yield 'held', cl, x[x.cluster != cl], q
    yield 'recovered', '2021_Golosov', x, data[data.source == '2021_Golosov']
    yr = data.source.str[:4].astype(int)
    first = yr.groupby(data.cluster).transform('min')
    for cutoff in [2020, 2021, 2023]:
        yield 'calendar', str(cutoff), data[yr <= cutoff], data[first > cutoff]


def pack(ref, q):
    import multicentre_lock as L
    pairs = np.stack([m for m in L.menus(ref) if len(m) == 2])
    assert not np.intersect1d(pairs, q.index.values).size
    sizes, weights, idx = [], [], []
    for _, t in q.groupby('group_id'):
        row = t.iloc[0]
        team = q[q.cluster == row.cluster]
        src = team[team.source == row.source]
        bb = src[src.backbone == row.backbone]
        weights.append(1./(q.cluster.nunique()*team.source.nunique()*src.backbone.nunique()*bb.group_id.nunique()))
        sizes.append(len(t))
        idx.extend(t.index)
    return pairs, np.array(idx), sizes, weights


def run(out):
    import pandas as pd
    import multicentre_lock as L
    from randomized_contrast import calendar_data
    from rdkit import rdBase
    examples = synthetic()
    out.mkdir(parents=True, exist_ok=True)
    data = calendar_data()
    k = L.base.design_matrix(data)
    assert L.base.RIDGE == .25
    eig, basis = np.linalg.eigh(k)
    assert eig.min() > -1.e-11
    explicit = basis*np.sqrt(np.maximum(eig, 0.))
    summary, rows, witnesses, compare = [], [], [], []
    old = pd.read_csv(L.DIR/'minimax/certificates.csv')
    bundle = dict(gram=k)
    for j, (study, cl, ref, q) in enumerate(cases(data)):
        key = dict(study=study, split=cl)
        pairs, ix, sizes, weights = pack(ref, q)
        prefix = study+'_'+cl+'_'
        for name, block in zip(('pairs', 'ix', 'sizes', 'weights'), (pairs, ix, sizes, weights), strict=True):
            bundle[prefix+name] = np.asarray(block)
        left, right = pairs.T
        n = len(left)
        c = k[:, left] - k[:, right]
        g = c[left]-c[right]+.25*np.eye(n)
        rule = certify(k[np.ix_(ix, ix)], c[ix], g, sizes, weights)
        s = rule['stats']
        phi = np.c_[explicit[ix], np.zeros((len(ix), n))]
        refs = np.c_[explicit[left]-explicit[right], .5*np.eye(n)]
        check = check_explicit(rule, phi, refs, 12345+j)
        assert abs(s['gap']) < 1.e-8
        summary.append(dict(**key, **s, **check))
        for a, lam in zip(rule['idx'], rule['lam'], strict=True):
            selected = data.loc[ix[rule['a'][a] > 0.], 'pair_id']
            witnesses.append(dict(**key, action=a, weight=lam, options=' '.join(selected)))
        for i, t in enumerate(ix):
            for u, (l, r) in enumerate(pairs):
                rows.append(dict(**key, menu=data.group_id[t], option=data.pair_id[t],
                                 left=data.pair_id[l], right=data.pair_id[r], scale=rule['scale'][u],
                                 draw=rule['prob'][u], center=rule['center'][i], slope=rule['slopes'][i, u],
                                 cap=s['cap'], uniform=rule['uniform'][i], no_data=rule['no_data'][i]))
        if study == 'held':
            assert ref.loc[left, 'backbone'].nunique() >= 8
            records = old[old.team == cl]
            assert len(records) == 8
            for z in records.itertuples():
                assert abs(z.initial-s['initial']) < 2.e-7 and z.actions == s['actions']
                compare.append(dict(**key, cost=z.cost, fixed_lower=z.certified_lower,
                                    fixed_upper=z.certified_upper, random_one_upper=s['upper'],
                                    conservative_gain=z.certified_lower-s['upper'],
                                    fraction=1.-s['upper']/z.certified_lower))
    for name, seq in [('bounds', summary), ('rules', rows), ('witnesses', witnesses),
                      ('deterministic', compare), ('synthetic', examples), ('orthogonal', orthogonal_tests())]:
        pd.DataFrame(seq).to_csv(out/(name+'.csv'), index=False, float_format='%.17g', lineterminator='\n')
    (out/'geometry.json').write_text(json.dumps({k:v.tolist() for k, v in bundle.items()},
                                             sort_keys=True, separators=(',', ':'))+'\n')
    audit = dict(scale='known unit ball', outcome_inputs=False, rdkit=rdBase.rdkitVersion,
                 ridge=.25, geometries=len(summary), numerical_tolerance=1e-8,
                 max_abs_gap=max(abs(z['gap']) for z in summary),
                 explicit_test_states=sum(z['states'] for z in summary),
                 deterministic_cells=len(compare), strict_cells=sum(int(z['conservative_gain'] > 1e-8) for z in compare))
    (out/'checks.json').write_text(json.dumps(audit, indent=2)+'\n')
    print(audit)
    print(pd.DataFrame(summary)[['split', 'test', 'D', 'KD', 'initial', 'upper', 'gap']])


if __name__ == '__main__':
    from threadpoolctl import threadpool_limits
    from rdkit import rdBase
    ap = ArgumentParser()
    ap.add_argument('--out', type=Path, required=True)
    with threadpool_limits(limits=1), rdBase.BlockLogs():
        run(ap.parse_args().out)
