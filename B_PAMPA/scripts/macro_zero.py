"""Post hoc zero-mean ablation using the same protected objectives and allocator."""
import argparse
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from macro_dependence import describe,resample,SEED,BOOT
from verify_macro import D, DEFAULT, table


def run(base,source,inputs,out):
    sys.path.append(str(base/'scripts'))
    from macro_plans import menu_options, optimize
    from formula_decision import kernel
    frozen=base/'results/closure/macro'
    info=json.loads((frozen/'inventory.json').read_text())
    assert sha256(source.read_bytes()).hexdigest()==info['source_sha256']
    file=inputs/'metadata.csv'
    assert sha256(file.read_bytes().replace(b'\r\n',b'\n')).hexdigest()==info['metadata']
    q=pd.read_csv(file)
    groups=[g.index.to_numpy() for _,g in q.groupby('group_id',sort=False)]
    k=kernel(q.variant_smiles)
    block=[menu_options(np.zeros(len(g)),.75*k[np.ix_(g,g)]+.25*np.eye(len(g)),SEED+j)
           for j,g in enumerate(groups)]
    panels=[]
    for method in ('integrated','bound','independent'):
        for cap,ids,objective in optimize(block,groups,method):
            panels.append(dict(method=method,cap=cap,spend=len(ids),objective=objective,
                        bought=' '.join(q.pair_id.iloc[ids])))
    out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(panels).to_csv(out/'zero_plans.csv',index=False,lineterminator='\n')

    raw=table(source)
    y=np.array([int(D*Decimal(raw[int(i[1:])-1]['logPeff'])) for i in q.pair_id])
    def evaluate(plan,p):
        mask=q.pair_id.isin(plan['bought'].split()).to_numpy()
        assert mask.sum()==int(plan['spend'])
        rows=[]
        for g in groups:
            gap=y[g].max()-y[g]
            bought=mask[g]
            assert bought.sum()!=1
            new=gap.copy()
            if bought.any():
                # Within the purchased set move all mass to a purchased maximum.
                # Tied maxima give identical value and hit.
                new[bought]=gap[bought].min()
            rows.append([p[g]@new/D,p[g]@(new<=1),p[g]@(gap-new)/D])
        return np.array(rows)
    p=1/q.groupby('group_id').pair_id.transform('size').to_numpy()
    zero={(r['method'],r['cap']):evaluate(r,p) for r in panels}
    costs={(r['method'],r['cap']):r['spend'] for r in panels}
    prior=pd.read_csv(frozen/'prior.csv')
    assert prior[['pair_id','group_id']].equals(q[['pair_id','group_id']])
    plans=table(frozen/'plans.csv')
    hist={int(r['cap']):evaluate(r,prior.historical_p.to_numpy()) for r in plans
          if r['method']=='integrated' and r['fit']=='historical'}
    archived={int(r['cap']):float(r['regret']) for r in table(frozen/'scored/scores.csv')
              if r['method']=='integrated' and r['fit']=='historical' and float(r['radius'])==0}
    for cap in hist:
        assert abs(hist[cap][:,0].mean()-archived[cap])<1e-12
    scaffold=describe(q.variant_smiles)['typed']
    sampler=resample(pd.factorize(q.group_id)[0],scaffold)
    draws=np.random.default_rng(SEED).integers(0,len(groups),(BOOT,len(groups)))
    rows=[]
    for (method,cap),values in zero.items():
        for reference,comparison in [('historical_integrated',hist[cap]),
                                     ('zero_integrated',zero['integrated',cap])]:
            if reference=='zero_integrated' and method=='integrated':continue
            d=values[:,0]-comparison[:,0]
            l,h=np.quantile(d[draws].mean(axis=1),[.025,.975])
            ci=sampler(d)
            rows.append(dict(method=method,cap=cap,spend=costs[method,cap],regret=values[:,0].mean(),
                hit=values[:,1].mean(),gain=values[:,2].mean(),reference=reference,
                reference_spend=cap if reference=='historical_integrated' else costs['integrated',cap],
                reference_regret=comparison[:,0].mean(),method_minus_reference=d.mean(),
                menu_q025=l,menu_q975=h,typed_q025=ci['q025'],typed_q975=ci['q975']))
    pd.DataFrame(rows).to_csv(out/'zero_scores.csv',index=False,float_format='%.13g',lineterminator='\n')
    print(dict(panels=len(panels),comparisons=len(rows),draws=BOOT,seed=SEED))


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
