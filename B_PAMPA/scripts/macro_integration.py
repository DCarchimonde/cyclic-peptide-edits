"""Numerical sensitivity of the frozen integrated allocation to Sobol scrambling."""
import argparse
from decimal import Decimal
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import ndtr, ndtri
from scipy.stats import qmc
from threadpoolctl import threadpool_limits

from verify_macro import D, DEFAULT, FITS, panel_stats, table

BASE_SEED=20261214
# Baseline, twelve additional disjoint scramble-seed ranges, and a nested size check.
DESIGNS=[(BASE_SEED+1000*j,12) for j in range(13)]+[(BASE_SEED,16)]


def choices(mu,p,cov,seed,power):
    n=len(mu)
    # Direct Gaussian positive-part formula for every ordered pair.
    gap=mu[None,:]-mu[:,None]
    sd=.4*np.sqrt(np.maximum(0.,2-2*cov))
    r=np.divide(gap,sd,out=np.zeros_like(gap),where=sd>0)
    pos=sd*np.exp(-.5*r*r)/np.sqrt(2*np.pi)+gap*ndtr(r)
    np.fill_diagonal(pos,0.)
    if n>2:
        base=ndtri(qmc.Sobol(n,scramble=True,seed=seed).random_base2(power))
        z=np.concatenate((base,-base))
        samples=np.ascontiguousarray((mu+.4*z@np.linalg.cholesky(cov).T).T)
        assert np.all(np.isfinite(samples))
    opts={0:(0,())}
    for k in range(2,n+1):
        for ix in combinations(range(n),k):
            items=np.array(ix)
            prob=p[items]
            if not prob.sum(): continue
            bound=prob@np.max(pos[np.ix_(items,items)],axis=1)
            value=bound
            if k>2:
                maximum=np.amax(samples[items],axis=0).mean()
                value=max(value,prob.sum()*maximum-prob@mu[items])
            score=round(float(value)*10**10)
            if score>opts.get(k,(-1,()))[0]:
                opts[k]=score,ix
    return {'integrated':opts}


def run(root,source,inputs,out):
    sys.path.append(str(root/'scripts'))
    from formula_decision import kernel
    from macro_plans import optimize
    frozen=root/'results/closure/macro'
    info=json.loads((frozen/'inventory.json').read_text())
    lock=json.loads((frozen/'lock.json').read_text())
    assert sha256(source.read_bytes()).hexdigest()==info['source_sha256']
    for name in ['prior.csv','plans.csv']:
        assert sha256((frozen/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==lock['assets'][name]
    file=inputs/'metadata.csv'
    assert sha256(file.read_bytes().replace(b'\r\n',b'\n')).hexdigest()==info['metadata']
    q=pd.read_csv(file)
    prior=pd.read_csv(frozen/'prior.csv',float_precision='round_trip')
    assert prior[['pair_id','group_id']].equals(q[['pair_id','group_id']])
    groups=[g.index.to_numpy() for _,g in q.groupby('group_id',sort=False)]
    K=kernel(q.variant_smiles)
    original={(r['fit'],int(r['cap'])):r for r in table(frozen/'plans.csv') if r['method']=='integrated'}
    records=[]; selected=[]
    for fit in FITS:
        mu=prior[fit].to_numpy()
        p=prior[fit+'_p'].to_numpy()
        for seed,power in DESIGNS:
            blocks=[choices(mu[g],p[g],.75*K[np.ix_(g,g)]+.25*np.eye(len(g)),seed+j,power)
                    for j,g in enumerate(groups)]
            for cap,ids,objective in optimize(blocks,groups,'integrated'):
                names=q.pair_id.iloc[ids].tolist()
                plan=original[fit,cap]
                old=set(plan['bought'].split())
                if (seed,power)==DESIGNS[0]:
                    assert names==plan['bought'].split()
                    assert objective==int(plan['objective_units'])
                records.append(dict(fit=fit,cap=cap,seed=seed,base_power=power,
                           spend=len(ids),added=len(set(names)-old),removed=len(old-set(names)),
                           overlap=len(old&set(names)),objective_units=objective,
                           panel_sha256=sha256(' '.join(names).encode()).hexdigest()))
                selected.append(set(ids))
            print(fit,seed,power,flush=True)
    # The audit was designed after inspecting the main scores. Only now read labels
    # for evaluation of all the alternative schedules. Do not select a new seed.
    data=table(source)
    y=[int(D*Decimal(data[int(i[1:])-1]['logPeff'])) for i in q.pair_id]
    ref={(r['fit'],int(r['cap'])):float(r['regret']) for r in table(frozen/'scored/scores.csv')
         if r['method']=='integrated' and float(r['radius'])==0}
    for rec,ids in zip(records,selected):
        w=[int(2*v) for v in prior[rec['fit']+'_p']]
        stats=np.array([panel_stats(g,ids,y,w,0) for g in groups])
        reg=stats[:,0].mean()/(2*D)
        rec.update(regret=reg,hit=stats[:,1].mean()/2,
                   loss_shift=reg-ref[rec['fit'],rec['cap']])
        if rec['added']==rec['removed']==0:
            assert abs(rec['loss_shift'])<1e-12
            rec['loss_shift']=0.
    rows=pd.DataFrame(records)
    summaries=[]
    for (fit,cap),z in rows.groupby(['fit','cap'],sort=False):
        base=z[z.base_power==12].iloc[0]
        more=z[z.base_power==12].iloc[1:]
        large=z[z.base_power==16].iloc[0]
        assert len(more)==12
        summaries.append(dict(fit=fit,cap=cap,original_spend=base.spend,
            original_regret=base.regret,repeats=len(more),distinct_repeats=more.panel_sha256.nunique(),
            same_as_original=int((more.panel_sha256==base.panel_sha256).sum()),
            max_added=more.added.max(),max_removed=more.removed.max(),
            min_regret=more.regret.min(),max_regret=more.regret.max(),
            larger_spend=large.spend,larger_added=large.added,larger_removed=large.removed,
            larger_regret=large.regret))
    out.mkdir(parents=True,exist_ok=True)
    for name,t in [('scrambles',rows),('integration_summary',pd.DataFrame(summaries))]:
        t.to_csv(out/(name+'.csv'),index=False,float_format='%.13g',lineterminator='\n')


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions.')
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--base',type=Path,default=DEFAULT)
    a.add_argument('--inputs',type=Path,required=True)
    a.add_argument('--csv',type=Path)
    a.add_argument('--out',type=Path,required=True)
    args=a.parse_args()
    with threadpool_limits(1):
        run(args.base,args.csv or args.base/'cache/jm1c02090_si_001.csv',args.inputs,args.out)
