"""Post-audit secondary scenarios. Retain all outcomes of the specified scenarios."""
from argparse import ArgumentParser
from pathlib import Path
from itertools import combinations
import pandas as pd
import numpy as np
from threadpoolctl import threadpool_limits
from rdkit import rdBase
import reviewed_external as B
from reviewed_external import S,I,L,m
from recovered_query import recover

def precision(x,y):
    table=pd.read_csv(m.ROOT/'audits/external/leeroux/record_check.tsv',sep='\t')
    means=table[table.parent_id==2289].set_index('id').mean_or_value.to_dict()
    original={'2013_CHUGAI':{'666':3.1e-5,'667':2.5e-5},
              '2018_Lee':{str(k):v*1e-6 for k,v in means.items()},
              '2020_Barlow':{k:v*1e-6 for k,v in {'No.3':5.5,'No.7':3.6,'No.8':4.9,'No.9':5.4}.items()}}
    z=y.copy()
    for r in x.itertuples():
        if r.source in original:
            key=r.name if r.source=='2020_Barlow' else r.variant
            z[r.Index]=np.log10(original[r.source][key])
            assert abs(y[r.Index]-z[r.Index])<.012
    return z

def run(out):
    x=S.check()
    x=x[~x.source.isin(B.EXCLUDE)].reset_index(drop=True)
    y=S.observed(x)
    variants=precision(x,y)
    target,external,_=recover()
    all_data=pd.concat([x,target],ignore_index=True)
    gram,state,nh=L.matrices(all_data)
    records=[]
    names=['2016_Hickey','2020_Barlow','2015_Marelli']
    for include in [False,True]:
        f=all_data if include else x
        for r in range(4):
            for excluded in combinations(names,r):
                subset=f[~f.source.isin(excluded)]
                splits=[(subset[subset.cluster!=c],q) for c,q in subset.groupby('cluster')]
                limit=min(a[a.groupby('group_id').pair_id.transform('size')==2].backbone.nunique() for a,q in splits)
                for n in sorted({min(limit,8),4}):
                    for ref,q in splits:
                        assert not any(L.separation(ref,q).values())
                        plans=I.policies(gram,state,nh,ref,q,n)
                        for p,order in plans.items():
                            scores=I.losses(f,q,gram,order,np.column_stack([np.r_[y,external],np.r_[variants,external]]))
                            records.append(dict(extra_source=include,removed='|'.join(excluded) or 'none',pairs=n,
                                               team=q.cluster.iloc[0],policy=p,archive=scores[0],precision=scores[1]))
    df=pd.DataFrame(records)
    out.mkdir(exist_ok=True,parents=True)
    df.to_csv(out/'by_team.csv',index=False,float_format='%.12g')
    g=df.groupby(['extra_source','removed','pairs','policy'],as_index=False)[['archive','precision']].mean()
    g.to_csv(out/'scenarios.csv',index=False,float_format='%.12g')
    print(g[g.pairs>4].pivot(index=['extra_source','removed','pairs'],columns='policy',values='precision').round(5))
    for p in ['leading','greedy','exchange']:
        rec=g[(g.pairs==8)&(g.removed=='none')&(~g.extra_source)&(g.policy==p)].archive.item()
        a=pd.read_csv(B.DIR/'reviewed/estimates.csv')
        ref=a[(a.population=='primary')&(a.arm=='external')&(a.policy==p)].regret.item()
        assert abs(ref-rec)<1e-11

if __name__=='__main__':
    arg=ArgumentParser()
    arg.add_argument('--out',type=Path,required=True)
    with rdBase.BlockLogs(),threadpool_limits(limits=1):run(arg.parse_args().out)
