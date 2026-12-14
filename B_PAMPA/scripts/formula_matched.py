"""Exploratory, after original isomer scoring. Reuse a panel once, match prior and cap."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
import formula_ref as r
import formula_decision as d
import budget_joint as b
from rdkit import rdBase

def run(meta,outcomes,arch,out):
    assert d.digest(meta)==d.SHA and d.digest(outcomes)==(arch/'formula_ref/outcomes.sha256').read_text().strip()
    f=pd.read_csv(meta)
    ref=r.bank()
    F=pd.concat([ref[f.columns],f],ignore_index=True)
    mu,K=d.train(F)
    pub=pd.read_csv(arch/'formula/frozen/manifest.csv').set_index('pair_id')
    np.testing.assert_allclose(mu[len(ref):],pub.loc[f.pair_id,'kernel'],atol=1e-10)
    histories=pd.read_csv(arch/'formula_ref/orders.csv').query('radius==2')
    # All 6 x 3 ordered schedules coincide. Shared acquisitions are charged only once.
    order=histories[['pairs','left','right']].drop_duplicates().sort_values('pairs')
    assert len(order)==8 and (histories.distinct_products==histories.cost).all()
    ix=dict(zip(F.pair_id,F.index))
    ids=np.column_stack([order[k].map(ix) for k in ('left','right')])
    y=np.r_[r.S.observed(ref),pd.read_csv(outcomes).set_index('pair_id').loc[f.pair_id,'y'].to_numpy()]
    q=F.iloc[len(ref):]
    menus=[m.index.to_numpy() for _,m in q.groupby('group_id',sort=False)]
    w=[1/(6*(q[q.source==F.source[i[0]]].group_id.nunique())) for i in menus]
    rows=[]
    for prior,m in [('kernel',mu),('flat',mu*0)]:
        for a in b.study(K,m,.4,ids,menus,list(F.variant_smiles),w,y,y,[1],F.pair_id):
            rows.append(dict(prior=prior,**a))
    g=pd.DataFrame(rows)
    original=pd.read_csv(arch/'formula_ref/estimates.csv').query('radius==2 and policy=="leading"')
    cols=['regret','hit']
    np.testing.assert_allclose(g.query('policy=="reference" and prior=="flat"')[cols],original[cols],atol=1.e-10)
    safe=pd.read_csv(arch/'formula/results/curves.csv').query('ordering=="forward" and scope=="pooled" and radius==0 and budget in @b.BUDGETS').copy()
    safe['policy']='protected_'+safe.policy
    safe['spend']=safe.cost
    cols=['prior','policy','budget','spend','regret','hit']
    tables=pd.concat([g[cols],safe[cols]],ignore_index=True)
    assert len(tables)==144
    out.mkdir(exist_ok=True,parents=True)
    d.save(out,'comparison',tables)
    d.save(out,'pooled_allocations',g)
    d.save(out,'means',tables.groupby(['prior','policy'],as_index=False)[['spend','regret','hit']].mean())
    print(tables.query('budget==10').to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--metadata',type=Path,required=True)
    p.add_argument('--outcomes',type=Path,required=True)
    p.add_argument('--archive',type=Path,default=b.ROOT/'results/value')
    p.add_argument('--out',type=Path,required=True)
    z=p.parse_args()
    with threadpool_limits(1),rdBase.BlockLogs():run(z.metadata,z.outcomes,z.archive,z.out)
