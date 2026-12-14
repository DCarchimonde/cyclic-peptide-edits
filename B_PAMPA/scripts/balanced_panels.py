"""Exact rational fixed-cost sampling for worst-case menu-wise protection.

Only menu sizes are used by balanced_law(). See the protection supplement for hypotheses.
CSV outputs contain aggregate metrics and menu-count laws, not raw readings.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import floor, sqrt
from pathlib import Path
import json
import random

import numpy as np
import pandas as pd

from verify_protection import partition_rows, worst_lp

FORM_HASH = '9f7ea57a2727fcebd21ecd82899f903256d6a68c195516733cce9a155b49619f'
MACRO_HASH = '4c75af7cbace883dfb0bc0106fc68df99dddb765f37a88938721548982445cad'
MACRO_PRIOR = '1d2e02339df9d0b5a6a3e127725754c1584085e7bd56050b5091c33fbfb95e93'
FORM_PRIOR = '6a211b13cbd47992eefec46922d30e489fc441a0e86c645bee6ea073ecf87964'


def digest(path):
    return sha256(path.read_bytes().replace(b'\r\n', b'\n')).hexdigest()


def balanced_law(counts, cap):
    """Return {(z2,...,zM): exact probability}.

    Descending systematic rounding for sizes >=4 and parity correction for
    sizes 2 and 3. This is a sufficient construction. If bounds fail the
    routine refuses a result, without claiming an impossibility.
    """
    if not counts or min(counts) < 2 or min(counts.values()) < 0:
        raise ValueError("Expected nonnegative menu counts at sizes >= 2")
    sizes = range(2, max(3, max(counts)) + 1)
    n = {m: int(counts.get(m, 0)) for m in sizes}
    total = sum(m*n[m] for m in sizes)
    if not 0 <= cap <= total or total < 1:
        raise ValueError("Invalid budget")
    rho = F(cap, total)
    cum = {sizes.stop: F(0)}
    for m in reversed(sizes[2:]):
        cum[m] = cum[m+1]+n[m]*rho
    cuts = sorted({F(0), F(1)} | {(-v) % 1 for v in cum.values()})
    law = defaultdict(F)
    for u, v in zip(cuts, cuts[1:]):
        z = {m: floor(cum[m]+u)-floor(cum[m+1]+u) for m in sizes[2:]}
        left = cap-sum(m*x for m,x in z.items())
        t = n[3]*rho
        a = floor(t)
        a -= (a-left) % 2
        q = (t-a)/2
        assert 0 <= q < 1
        for b,w in [(a,1-q),(a+2,q)]:
            if not w:
                continue
            z[3] = b
            z[2] = (left-3*b)//2
            if any(not 0 <= z[m] <= n[m] for m in sizes):
                raise ValueError("Construction outside range. No impossibility implied.")
            law[tuple(z[m] for m in sizes)] += (v-u)*w
    assert sum(law.values()) == 1 and all(w > 0 for w in law.values())
    assert all(sum(m*x for m,x in zip(sizes,z,strict=True)) == cap for z in law)
    for m in sizes:
        assert sum(w*z[m-2] for z,w in law.items()) == n[m]*rho
    return dict(sorted(law.items()))


def draw(groups, law, seed):
    """One exact draw from integer tickets, then uniform groups by size."""
    from math import lcm
    rng = random.Random(seed)
    ticks = lcm(*(q.denominator for q in law.values()))
    i = rng.randrange(ticks)
    by_size = defaultdict(list)
    for g in groups:
        by_size[len(g)].append(g)
    for z,q in law.items():
        i -= int(q*ticks)
        if i < 0:
            return [item for m,b in enumerate(z,2)
                    for group in rng.sample(by_size[m],b) for item in group]
    raise ValueError("Invalid law")


def protected(p,y,e):
    """Full-menu update only. Unselected menus leave prior mass unchanged."""
    j = int(np.argmax(y))
    gaps = np.maximum(0., (y[j]-e)-(y+e))
    q = p.copy()
    q[gaps>0.] = 0.
    q[j] += p[gaps>0.].sum()
    return q, p@gaps


def moments(law, weights_by_size):
    """Mean and SD of total improvement across panels under the design."""
    mean = second = 0.
    for z,prob in law.items():
        mu = var = 0.
        for m,scores in weights_by_size.items():
            a = z[m-2]
            n = len(scores)
            mu += a*np.mean(scores)
            if n > 1:
                var += a*(n-a)/(n-1)*np.var(scores,ddof=0)
        mean += float(prob)*mu
        second += float(prob)*(mu*mu+var)
    return mean, sqrt(max(0., second-mean*mean))


def toy_checks():
    """Independent finite game with all feasible pairs/triples and sparse priors."""
    tests = 0
    for menus, costs, k, expected in [
        ([[0,1],[2,3]], [1]*4, 2, F(1,2)),
        ([[0,1],[2,3]], [1]*4, 3, F(1,2)), # cannot attain 3/4
        ([[0,1],[1,2]], [1]*3, 2, F(1,2)), # overlap
        ([[0,1],[2,3,4]], [2,1,1,1,1], 3, F(1,2)),
        ([[0,1,2],[3,4,5]], [1]*6, 3, F(1,2)),
    ]:
        actions = [set(v) for b in range(len(costs)+1)
                   for v in combinations(range(len(costs)), b)
                   if sum(costs[i] for i in v)<=k]
        for radius in (0., .1):
            for prior in ('unique','uniform','partial'):
                rows = []
                for group in menus:
                    m = len(group)
                    p = np.zeros(m)
                    p[:{'unique':1,'uniform':m,'partial':2}[prior]] = 1.
                    p /= p.sum()
                    sub = [{i for i,j in enumerate(group) if j in s} for s in actions]
                    rows.extend(partition_rows(p, [radius]*m, sub, [set(range(m))]))
                got = worst_lp(np.array(rows),len(actions))
                assert abs(got-float(expected)) < 1e-9
                tests += 1
    # Check variance formula against the literal sample space.
    scores = {2: [.2,.5,.6,.8,.9,.1,.3,.7], 3: [.6,.6,.7,.75,.2,.9,.1,.2]}
    law = balanced_law({2:8,3:8},14)
    mean, sd = moments(law,scores)
    m1 = m2 = 0.
    for (a,b),prob in law.items():
        values = [sum(u)+sum(v) for u,v in product(combinations(scores[2],a),combinations(scores[3],b))]
        m1 += float(prob)*np.mean(values)
        m2 += float(prob)*np.mean(np.square(values))
    assert abs(m1-mean) < 1e-12 and abs(sqrt(m2-m1**2)-sd) < 1e-12
    return tests


def run(args):
    fp = args.archive/'value/formula/frozen/manifest.csv'
    mp = args.archive/'closure/macro/prior.csv'
    assert digest(fp)==FORM_PRIOR and digest(mp)==MACRO_PRIOR
    formula = pd.read_csv(fp, float_precision='round_trip')
    macro = pd.read_csv(mp, float_precision='round_trip')
    datasets = [
        ('formula', formula, 40, 16, [10], ['kernel','flat'], [0.,.01,.05]),
        ('macro', macro, 693, 239, [69,172,173,346,519,693], ['historical','singletons'], [0.,.01,.05,.1]),
    ]
    laws, policies = [], []
    for name,frame,N,H,caps,priors,radii in datasets:
        groups = [g.index.to_numpy() for _,g in frame.groupby('group_id',sort=False)]
        assert frame.pair_id.is_unique and len(frame)==N and len(groups)==H
        sizes = Counter(map(len,groups))
        for k in caps:
            assert k >= max(sizes)
            rho = F(k,N)
            law = balanced_law(sizes,k)
            for z,prob in law.items():
                laws.append(dict(study=name,cap=k,rho=str(rho),probability=str(prob),
                                 **{'n'+str(i):d for i,d in enumerate(z,2)}))
            for seed in range(24):
                picked = set(draw(groups,law,seed))
                assert len(picked)==k and all(len(picked.intersection(g)) in (0,len(g)) for g in groups)
            policies.append((name,frame,N,H,priors,radii,groups,k,law))
    # All probabilities above depend on costs and sizes alone.
    assert digest(args.formula)==FORM_HASH
    assert sha256(args.macro.read_bytes()).hexdigest()==MACRO_HASH
    series = pd.read_csv(args.formula).set_index('pair_id',verify_integrity=True).y
    values = pd.read_csv(args.macro, usecols=['logPeff']).logPeff.to_numpy()
    assert len(values)==3600
    ys = {'formula':series.loc[formula.pair_id].to_numpy(),
          'macro':values[[int(x[1:])-1 for x in macro.pair_id]]}
    results = []
    for name,frame,N,H,priors,radii,groups,k,law in policies:
        r = k/N
        y = ys[name]
        assert np.isfinite(y).all()
        if name=='formula':
            src = frame.groupby('source').group_id.nunique()
            weights = [1./len(src)/src[frame.source[i[0]]] for i in groups]
        else:
            weights = [1./H]*H
        assert abs(sum(weights)-1.)<1e-12
        for prior,e in product(priors,radii):
            by_size = defaultdict(list)
            base=hit=cert=gain=0.
            for ix,w in zip(groups,weights,strict=True):
                f = frame.loc[ix,prior].to_numpy()
                p = (f>=f.max()-1e-7).astype(float)
                p /= p.sum()
                if name=='macro':
                    np.testing.assert_allclose(p,frame.loc[ix,prior+'_p'].to_numpy(),atol=1e-12)
                yy = y[ix]
                q,c = protected(p,yy,e)
                gap = yy.max()-yy
                delta = (p-q)@gap
                assert delta >= c-1.e-12
                by_size[len(ix)].append(w*delta)
                base += w*p@gap
                hit += w*((1-r)*p+r*q)@(gap<=1e-7)
                cert += w*r*c
                gain += w*r*delta
            mean,sd = moments(law,by_size)
            assert abs(mean-gain)<1e-12
            if e==0.:
                assert abs(gain-r*base)<1e-12 and abs(cert-gain)<1e-12
            results.append(dict(study=name,prior=prior,radius=e,N=N,menus=H,cap=k,rho=r,
                                baseline=base,regret=base-gain,gain=gain,certificate=cert,
                                hit=hit,regret_design_sd=sd))
    args.out.mkdir(parents=True,exist_ok=True)
    for key,rows in [('balanced_laws',laws),('balanced_scores',results)]:
        df = pd.DataFrame(rows)
        if key=='balanced_laws':
            for col in df.columns[4:]:
                df[col] = df[col].fillna(0).astype(int)
        df.to_csv(args.out/(key+'.csv'),index=False,float_format='%.15g',lineterminator='\n')
    checks = dict(toy_lp_games=toy_checks(),exact_laws=len(policies),verified_draws=len(policies)*24,
                  score_rows=len(results),post_hoc=True)
    (args.out/'balanced_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
    print(checks)


if __name__=='__main__':
    a = ArgumentParser()
    a.add_argument('--archive',type=Path,required=True,help='B_PAMPA/results')
    a.add_argument('--formula',type=Path,required=True,help='Historical formula/work/outcomes.csv')
    a.add_argument('--macro',type=Path,required=True,help='Original ACS jm1c02090_si_001.csv')
    a.add_argument('--out',type=Path,required=True)
    run(a.parse_args())
