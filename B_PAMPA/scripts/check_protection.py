"""Check the 40-option law using rational witnesses and alternative budgets.

The optional no-singleton comparison is exploratory and was added after the
historical outcomes and the 9/11 pilot results had been seen.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import json

import numpy as np
import pandas as pd

from formula_protection import (design, digest, full_flow, payoff, scenarios,
                                YHASH, CAP, protected)


def ratios(fit):
    menus, mass = fit['menus'], fit['mass']
    e = fit['radius']
    union = set.union(*fit['targets'])
    binary = [set(m) for m in menus if len(m)==2 and set(m)<=union]
    triple, = [set(m) for m in menus if len(m)==3 and set(m)<=union]
    other = next(set(m) for m in menus if len(m)==3 and not set(m)&union)
    assert all(any(m<=t for t in fit['targets']) for m in binary+[triple])
    # In any scenario each binary contributes up to 1. For a triple the
    # weighted sum of three singleton-high normalized scenarios contributes
    # 1.5 in full and 0.5 for each within-triple pair on these two priors.
    ix = next(j for j,m in enumerate(menus) if set(m)==triple)
    p = dict(zip(menus[ix], [F(float(q)).limit_denominator(3) for q in mass[ix]], strict=True))
    assert sum(p.values())==1 and max(p.values())<1
    coeff = ({i:F(1,2) for i in p} if len(set(p.values()))==1 else
             {i:(F(1,4) if q else F(1)) for i,q in p.items()})
    def triple_weight(panel):
        return sum(coeff[j]*sum(p[i] for i in panel&triple if i!=j)/(1-p[j])
                   for j in triple&panel)
    assert triple_weight(triple)==F(3,2)
    assert all(triple_weight(set(s))==F(1,2) for s in combinations(triple,2))
    # A perfect panel spends at most ten. In no-singleton exact-spend
    # mode an active selection of size nine cannot be completed.
    for k in range(CAP+1):
        for tpl in combinations(sorted(union),k):
            S = set(tpl)
            nb = sum(b<=S for b in binary)
            nt = triple_weight(S)
            assert F(nb)+nt <= F(9,2)
            if k!=9 and all(len(S&m)!=1 for m in binary+[triple]):
                # Weight each binary by 3/2 and triple tests by 3.
                assert F(3,2)*nb+3*nt <= F(15,2)
    # Upper bound above: (15/2)/(4*3/2+3*3/2)=5/7.
    rows = scenarios(menus,mass,e,fit['targets'])
    opt,arcs,_,count = full_flow(rows, CAP, no_singletons=True)
    assert abs(opt-5/7)<1e-10
    # Choose each of three triple omissions at probability 1/7. With the
    # remaining 4/7 choose two complete binaries and one extra full triple.
    panels = [union-{i} for i in sorted(triple)]
    probs = [F(1,7)]*3
    for a,b in combinations(binary,2):
        panels.append(a|b|triple|other)
        probs.append(F(2,21))
    assert sum(probs)==1
    assert all(len(S)==CAP and all(len(S.intersection(m))!=1 for m in menus) for S in panels)
    assert abs((payoff(rows,panels)@np.array(list(map(float,probs)))).min()-5/7)<1e-10
    return panels, probs, arcs, count


def score(fit,y,data,S):
    src = data.groupby('source').group_id.nunique()
    total = np.zeros(4)
    for ids,p in zip(fit['menus'],fit['mass'],strict=True):
        w = 1./len(src)/src[data.source[ids[0]]]
        gap = y[ids].max()-y[ids]
        z = np.where(np.isin(ids,list(S)),y[ids],np.nan)
        q,c = protected(p,z,fit['radius'])
        assert c<=float((p-q)@gap)+1e-10
        total += w*np.array([p@gap, q@gap, c, q@(gap<=1e-7)])
    return total


def run(args):
    frozen=args.archive/'frozen'
    lock = json.loads((frozen/'lock.json').read_text())
    for name in ('manifest','plans'):
        assert digest(frozen/(name+'.csv'))==lock[name]
    data = pd.read_csv(frozen/'manifest.csv',float_precision='round_trip')
    plans = pd.read_csv(frozen/'plans.csv',keep_default_na=False,float_precision='round_trip')
    details = []
    for p in ['kernel','flat']:
        for e in [0.,.01,.05]:
            fit = design(data,plans,p,e)
            details.append((fit,*ratios(fit)))
    assert digest(args.formula)==YHASH
    y = pd.read_csv(args.formula).set_index('pair_id',verify_integrity=True).y.loc[data.pair_id].to_numpy()
    rows,proposals = [],[]
    for fit,panels,probs,arcs,count in details:
        p,e = fit['prior'],fit['radius']
        summary = sum(float(q)*score(fit,y,data,S) for S,q in zip(panels,probs,strict=True))
        b,r,c,h = summary
        rows.append(dict(prior=p,radius=e,spend=CAP,ratio='5/7',baseline=b,regret=r,
                         certificate=c,hit=h,flow_arcs=arcs,threshold_constraints=count))
        for S,q in zip(panels,probs,strict=True):
            proposals.append(dict(prior=p,radius=e,probability=str(q),
                                  manifest_rows=' '.join(map(str,sorted(S)))))
    args.out.mkdir(exist_ok=True,parents=True)
    for file,table in [('no_singleton_scores',rows),('no_singleton_laws',proposals)]:
        pd.DataFrame(table).to_csv(args.out/(file+'.csv'),index=False,float_format='%.15g',lineterminator='\n')
    print(pd.DataFrame(rows).to_string(index=False))


if __name__=='__main__':
    a = ArgumentParser()
    a.add_argument('--archive',type=Path,required=True)
    a.add_argument('--formula',type=Path,required=True)
    a.add_argument('--out',type=Path,required=True)
    run(a.parse_args())
