"""Prepare the numerical source tables for Figure 6 from the study archive.
Usage: python plots/extract6.py path/to/B_PAMPA/synthesis/general
No assay identities or structures are exported.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

source = Path(sys.argv[1])
dest = Path(__file__).resolve().parents[1] / 'data' / 'f6'
dest.mkdir(parents=True,exist_ok=True)
kin = pd.read_csv(source / 'panel/post/contrasts.csv')
pk = pd.read_csv(source / 'independent/out/contrasts.csv')
x = pd.read_csv(source / 'independent/out/cases.csv')
rows = []
for t in kin[(kin.subset=='all')&(kin.base=='blind_gauss')&(kin.arm=='gauss')].itertuples():
    rows.append((t.src,t.k,t.n,t.delta,t.lo,t.hi,t.wins,t.losses))
for t in pk[(pk.arm=='gauss')&(pk.ref=='static741')].itertuples():
    rows.append(('pkis2',t.k,406,t.diff,t.lo,t.hi,t.better,t.worse))
df = pd.DataFrame(rows,columns=['archive','reads','n','mean','lo','hi','wins','losses'])
assert df.shape==(12,8)
df.to_csv(dest/'intervals.csv',index=False)
methods=['static741','gauss','mean','tree','guard','greedy','smooth']
wide=x.pivot(index='assay',columns=['arm','k'],values='regret')
paths=x.pivot(index='assay',columns=['arm','k'],values='path')
table={}
for tag in methods:
    budgets=[2,4,8,16] if tag in ['static741','gauss'] else [8]
    for k in budgets:
        table[f'{tag}_{k}']=wide[tag][k]
        if k>2 and len(budgets)>1:
            assert (paths[tag][k].str.split('.').str[:k//2].str.join('.')==paths[tag][k//2]).all()
rows=pd.DataFrame(table).reset_index(drop=True)
assert np.allclose(rows.to_numpy(),rows.to_numpy().round(1),atol=1e-8,rtol=0)
rows.to_csv(dest/'pkis2_regret.csv',index=False,float_format='%.1f')
