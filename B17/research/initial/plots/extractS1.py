"""Optional rebuild from B_PAMPA at f9bbc24347b44dd432848908f0207aeef86be6d0."""
import sys
from pathlib import Path
import pandas as pd
import numpy as np
root=Path(sys.argv[1])
out=Path(__file__).resolve().parents[1]/'data/fs1';out.mkdir(exist_ok=True,parents=True)
def save(x,f):x.to_csv(out/(f+'.csv'),index=False,float_format='%.14g',lineterminator='\n')
def read(f):return pd.read_csv(root/(f+'.csv'))
meth=['greedy','exchange','leading_exchange']
original=read('results/structure_strata/means').query("scope=='all' and level=='all'")
held=read('results/protocol_generalization/means')
dataset=[]
for scheme,df in [('Repeated',original),('Sublibrary',held)]:
    for (src,method),part in df[df.method.isin(meth)].groupby(['target','method']):
        q=part.query('cost>0')
        assert sorted(q.cost)==list(range(2,17,2))
        av=q.regret.mean()
        assert abs(av-part.loc[part.cost==0,'regret'].item())<1e-12
        dataset.append(dict(split=scheme,study=src.split('_')[1],method=method,regret=av))
save(pd.DataFrame(dataset),'development')
prefix='results/closure/source_audit/results/'
sum0=read(prefix+'summary'); priors=read(prefix+'priors');pop=read(prefix+'population').set_index('pool')
r=[]
for pool,variant in [('archive','CSV'),('drop_mixed','remove_14_18'),('drop_Ly','remove_Ly')]:
    v=sum0[(sum0.pool==pool)&(sum0.scenario==variant)].set_index('policy').regret
    w=priors[(priors.pool==pool)&(priors.center=='CSV')].set_index('forecast').regret
    assert abs(v.leading-w.flat_plus_agreement)<1e-12
    r.append(dict(pool=pool,n=pop.loc[pool,'menus'],products=pop.loc[pool,'products'],
                  greedy=v.greedy,exchange=v.exchange,nested=v.D_nested,agreement=v.leading,NH=w.kernel_counts,plus=w.NH_plus_agreement))
save(pd.DataFrame(r),'teams')
price=read('synthesis/reference/results/summary').query("pool=='drop_mixed' and prior=='NH' and policy!='projected'")
budget=read('synthesis/reference/results/budgets').query("pool=='drop_mixed' and prior=='NH' and policy!='projected'")
for row in price.itertuples():
    q=budget[(budget.policy==row.policy)&(budget.price==row.price)]
    assert sorted(q.cap)==list(range(2,17,2))
    for k in ['regret','spend','refs','direct']:assert abs(q[k].mean()-getattr(row,k))<1e-10
save(price[['policy','price','regret','refs','direct','spend']],'prices')
h=read('synthesis/geometry/out/history')
assert len(h)==64 and h.team.nunique()==8 and h.groupby('cap').team.nunique().eq(8).all()
t=h.groupby('cap',as_index=False).agg(products=('products','sum'),complete=('complete','mean'),partial=('partial','mean'))
save(t,'cap')
